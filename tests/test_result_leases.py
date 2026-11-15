"""result_leases: the binary writer writes from a reused result ring without copying it, and the
ring waits for the writer (back-pressure)."""
import os
import threading
import time

import numpy as np

import torchgwas.sumstats as sumstats
from torchgwas.result_leases import ResultLeases
from torchgwas.sumstats import BinarySumstatsWriter, open_binary_sumstats


def _chunks(rows, traits, count):
    rng = np.random.default_rng(3)
    return [tuple(rng.normal(size=(rows, traits)).astype(np.float32) for _ in range(3)) for _ in range(count)]


def test_the_writer_writes_from_a_reused_ring_and_the_ring_waits_for_it(tmp_path, monkeypatch):
    rows, traits, count, slots = 3, 2, 8, 2
    want = _chunks(rows, traits, count)
    ring = [[np.empty((rows, traits), dtype=np.float32) for _ in range(3)] for _ in range(slots)]
    leases = ResultLeases()
    for slot in range(slots):
        leases.lend(slot, *ring[slot])
    # A slow disk: a slot refilled before its write finished would corrupt the file.
    real_write = os.write

    def slow_write(fd, data):
        time.sleep(0.01)
        return real_write(fd, data)
    monkeypatch.setattr(sumstats.os, 'write', slow_write)
    writer = BinarySumstatsWriter(directory=tmp_path / 'out', n_variants=rows * count,
                                  trait_names=['a', 'b'], n_samples=10, df=8,
                                  block_bytes=rows * traits * 4,   # every chunk passes through unstaged
                                  result_leases=leases)
    for index, values in enumerate(want):
        slot = index % slots
        leases.wait_free(slot)            # the scan, before its next DMA into the slot
        for buffer, value in zip(ring[slot], values):
            buffer[...] = value
        beta, t, logp = ring[slot]        # views into the ring, as a lent chunk
        writer.write_chunk(index * rows, (index + 1) * rows, beta, t, logp)
    writer.close()
    beta, t, logp, _ = open_binary_sumstats(tmp_path / 'out')
    for got, column in ((beta, 0), (t, 1), (logp, 2)):
        np.testing.assert_array_equal(np.asarray(got), np.concatenate([values[column] for values in want]))
    summary = leases.summary()
    assert summary['lease_holds'] == 3 * count      # every array went to disk from the ring
    assert summary['lease_waits'] > 0               # and the ring waited for the slow writer


def test_memory_the_scan_does_not_lend_is_not_held():
    leases = ResultLeases()
    lent = np.zeros(8, dtype=np.float32)
    leases.lend(0, lent)
    assert leases.hold_for(np.zeros(4, dtype=np.float32)) is None
    hold = leases.hold_for(lent[2:6])
    assert hold is not None
    hold.release()
    hold.release()                                   # once only
    leases.wait_free(0)                              # free again: returns at once


def test_abort_frees_a_waiting_scan():
    leases = ResultLeases()
    lent = np.zeros(4, dtype=np.float32)
    leases.lend(0, lent)
    leases.hold_for(lent)                            # a writer that will never finish
    waiter = threading.Thread(target=leases.wait_free, args=(0,))
    waiter.start()
    time.sleep(0.05)
    assert waiter.is_alive()
    leases.abort()
    waiter.join(timeout=5)
    assert not waiter.is_alive()
