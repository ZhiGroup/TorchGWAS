"""Let the binary writer write a scan's results straight from its pinned result ring.

A CUDA scan's results reach the host by DMA into a small ring of pinned
buffers, one slot per chunk in flight. A slot is refilled `depth` chunks later,
so a consumer that keeps a chunk past the next one needs its own copy: until
now every chunk was copied out of its slot (12 bytes a cell: beta, t and
-log10 P), and the binary writer then queued that copy to its writer threads.

With ResultLeases the scan hands out views into the slot, valid until the
consumer asks for the next chunk, exactly as a borrowed result. A consumer that
writes asynchronously holds the slot for each array it queues (hold_for) and
its writer thread releases the hold once the array is on disk. Before the next
DMA into a slot the scan waits until nothing holds it (wait_free): that wait is
storage's back-pressure on the scan, which stalls the GPU loop rather than
copying. A consumer that holds nothing gets plain borrow semantics, so a
lease-unaware one cannot deadlock the scan.

A held array is found by its address inside the slot's registered buffers, so
wrappers that rebuild chunk tuples or rebase variant indices change nothing.
"""

from __future__ import annotations

import threading
import time


class ResultLeases:
    """Slot holds shared by one scan (the lender) and its writer (the holder)."""

    def __init__(self):
        self._condition = threading.Condition()
        self._ranges = {}      # slot -> [(first byte, end byte)] of its pinned buffers
        self._holds = {}       # slot -> outstanding holds
        self._aborted = False
        self.wait_seconds = 0.0
        self.waits = 0
        self.holds = 0

    def lend(self, slot, *buffers):
        """Register `slot`'s pinned buffers (tensors or arrays); a reallocated slot is registered again."""
        ranges = []
        for buffer in buffers:
            if buffer is None:
                continue
            first, nbytes = _extent(buffer)
            ranges.append((first, first + nbytes))
        with self._condition:
            self._ranges[slot] = ranges
            self._holds.setdefault(slot, 0)

    def wait_free(self, slot):
        """Block until nothing holds `slot`: the scan, before its next DMA into it."""
        with self._condition:
            if not self._holds.get(slot, 0) or self._aborted:
                return
            started = time.perf_counter()
            while self._holds.get(slot, 0) and not self._aborted:
                self._condition.wait()
            self.wait_seconds += time.perf_counter() - started
            self.waits += 1

    def hold_for(self, array):
        """Hold the slot whose buffers contain `array`'s memory; None for memory the scan does not lend."""
        first, nbytes = _extent(array)
        with self._condition:
            for slot, ranges in self._ranges.items():
                if any(low <= first and first + nbytes <= high for low, high in ranges):
                    self._holds[slot] += 1
                    self.holds += 1
                    return _Hold(self, slot)
        return None

    def _release(self, slot):
        with self._condition:
            held = self._holds[slot] - 1
            if held < 0:
                raise RuntimeError('a result slot was released more often than it was held')
            self._holds[slot] = held
            if held == 0:
                self._condition.notify_all()

    def abort(self):
        """Free every slot: a failed writer must not leave the scan waiting."""
        with self._condition:
            self._aborted = True
            self._condition.notify_all()

    def summary(self):
        return dict(lease_holds=self.holds, lease_waits=self.waits, lease_wait_seconds=self.wait_seconds)


class _Hold:
    """One queued array's claim on its slot; release() once, from whoever finished with it."""

    __slots__ = ('_leases', '_slot', '_released')

    def __init__(self, leases, slot):
        self._leases, self._slot, self._released = leases, slot, False

    def release(self):
        if not self._released:
            self._released = True
            self._leases._release(self._slot)


def _extent(buffer):
    """(first byte address, byte length) of a tensor or array."""
    if hasattr(buffer, 'data_ptr'):
        return int(buffer.data_ptr()), int(buffer.numel() * buffer.element_size())
    interface = buffer.__array_interface__
    return int(interface['data'][0]), int(buffer.nbytes)
