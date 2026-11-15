"""The exact mixed-model score test, for null_model='mixed' with missing_phenotype='exact'.

Each phenotype k is tested on its own observed samples S_k with its own null
model, Sigma_k = tau_e I + tau_g K over S_k and
P_k = Sigma^-1 - Sigma^-1 Z (Z' Sigma^-1 Z)^+ Z' Sigma^-1:

    U = g' P y,   V = g' P g,   z = U / sqrt(V),   BETA = U / V,

GMMAT's score test, which TorchGWAS2's two-step statistic approximates by
V ~ g' P_S g / c1 (an OLS residual sum over one constant per phenotype).

It runs as the scan's complete-case plan (complete_case.CompleteCasePlan's
interface): every route hands correct() the centred calls (missing calls at
the variant mean), their sum of squares, Z'g and the products with the
standardised pseudo-phenotypes, and correct() replaces t and beta by z and
BETA. What it reuses:

- U is the scan's product: the pseudo-phenotype is e = c1 P y, standardised
  by its SD over S_k, so g' P y = product x SD / c1.
- Samples with no relative in the kinship and the most common diagonal d
  (the usual case for a relatives-only kinship) all have
  Sigma^-1 = w = 1 / (tau_e + tau_g d) on S_k, so their part of g'Sigma^-1 g
  and Z'Sigma^-1 g is w times sum_S g^2 and Z_S' g: the complete-case plan's
  per-pattern sums, downdated over the missing cells only.
- The rest (the families, and any sample with another diagonal) are blocks:
  each family's Sigma restricted to the phenotype's observed members, inverted
  once per phenotype at setup (a missing member's row and column zero). Per
  chunk they cost one product over the related samples' calls for Z'Sigma^-1 g
  and one over their within-family call products for g'Sigma^-1 g.

Without a kinship the model is OLS with tau_e = sigma^2, and z is the score
test g'r / (sigma sqrt(g' P_S g)), r the OLS residuals.
"""
from __future__ import annotations

import numpy as np

from .complete_case import complete_case_basis

# Variant rows per block of within-family call products (rows x sum of s^2 floats).
PRODUCT_CELLS = 1 << 26


class ExactScoreModel:
    """The null models the exact score test needs, per phenotype column (from null_model.fit_null_model)."""

    def __init__(self, kinship, tau, c1, sd):
        self.kinship = kinship
        self.tau = np.asarray(tau, dtype=np.float64)
        self.c1 = np.asarray(c1, dtype=np.float64)
        self.sd = np.asarray(sd, dtype=np.float64)

    def select(self, columns):
        """This model for a trait tile (a slice or index array of columns)."""
        return ExactScoreModel(self.kinship, self.tau[columns], self.c1[columns], self.sd[columns])

    def plan(self, base, q_matrix, n_samples, n_traits, device):
        """The scan's plan: base is its CompleteCasePlan for the traits with missing values, or None."""
        if self.c1.shape != (n_traits,):
            raise ValueError('the exact score model must have one entry per trait of this scan')
        return ExactScorePlan(self, base, q_matrix, int(n_samples), device)


class ExactScorePlan:
    """CompleteCasePlan's interface; correct() leaves z and BETA of the exact score test in t and beta."""

    needs_calls = True

    def __init__(self, model, base, q_matrix, n_samples, device):
        import torch
        self.model, self.base = model, base
        self.n_samples = n_samples
        self.n_traits = traits = model.c1.size
        self.traits = np.arange(traits, dtype=np.int64)      # every trait: correct() needs all products
        basis = complete_case_basis(n_samples, q_matrix)     # Z = [1/sqrt(n), Q], the scan's
        rank = basis.shape[1]
        t = dict(dtype=torch.float64, device=device)
        tau = torch.as_tensor(model.tau, **t)
        # Observed (samples x traits) from the base plan's missing rows.
        observed = np.ones((n_samples, traits), dtype=bool)
        if base is not None:
            for position, trait in enumerate(base.traits):
                observed[base.rows[base.pattern_of_trait[position]], trait] = False
        kinship = model.kinship
        diagonal = np.ones(n_samples) if kinship is None else np.asarray(kinship.diagonal, dtype=np.float64)
        groups = [] if kinship is None else [g for g in kinship.families(device) if g[0] > 1]
        single = np.ones(n_samples, dtype=bool)
        for _, index, _ in groups:
            single[index.reshape(-1).cpu().numpy()] = False
        values, counts = np.unique(diagonal[single], return_counts=True)
        d = float(values[counts.argmax()]) if values.size else 1.0
        # Samples without relatives but another diagonal join the blocks, as 1 x 1.
        odd = np.flatnonzero(single & (diagonal != d))
        if odd.size:
            groups.append((1, torch.as_tensor(odd[:, None], device=device),
                           torch.as_tensor(diagonal[odd].reshape(-1, 1, 1), **t)))
        # w: Sigma^-1 of a sample with no relative and diagonal d (Sigma = tau_e I + tau_g K).
        self.w = 1.0 / (tau[:, 0] + tau[:, 1] * d)
        z_all = torch.as_tensor(basis, **t)
        observed_t = torch.as_tensor(observed, device=device)
        # Z_S' Sigma^-1 Z_S over every sample at weight w, then each block's correction.
        gram = z_all.T @ z_all
        zsz = gram.expand(traits, rank, rank).clone()
        if base is not None:
            for position, trait in enumerate(base.traits):
                zm = z_all[torch.as_tensor(base.rows[base.pattern_of_trait[position]], device=device)]
                zsz[trait] -= zm.T @ zm
        information = self.w[:, None, None] * zsz
        self.groups, columns, cross = [], [], []
        start = 0
        for size, index, kin in groups:
            count = index.shape[0]
            members = observed_t[index].to(torch.float64)                    # B x s x K
            m = members.permute(0, 2, 1)                                      # B x K x s
            sigma = tau[None, :, 0, None, None] * torch.eye(size, **t) + tau[None, :, 1, None, None] * kin[:, None]
            # Restricted to the observed members: a missing one keeps an identity row and column, then zero.
            sigma = sigma * m[..., :, None] * m[..., None, :] + torch.diag_embed(1.0 - m)
            inverse = torch.linalg.inv(sigma) * m[..., :, None] * m[..., None, :]
            # Less what w already counts for the observed members (every sample enters at w first).
            inverse = inverse - torch.diag_embed(self.w[None, :, None] * m)
            zb = z_all[index]                                                 # B x s x r
            sz = inverse @ zb[:, None]                                        # B x K x s x r
            information += torch.einsum('bsr,bksq->krq', zb, sz)
            cross.append(sz.permute(0, 2, 1, 3).reshape(count * size, traits * rank))
            self.groups.append(dict(size=size, count=count, rows=slice(start, start + count * size),
                                    blocks=inverse.permute(0, 2, 3, 1).reshape(count * size * size, traits)
                                    .to(torch.float32)))
            columns.append(index.reshape(-1))
            start += count * size
        # (Z' Sigma^-1 Z)^+, the pseudo-inverse a covariate constant on S_k needs (as the plan's).
        values, vectors = torch.linalg.eigh(information)
        keep = values > 1e-9 * values.amax(-1, keepdim=True).clamp_min(1e-300)
        self.cov = (vectors * torch.where(keep, 1.0 / values, 0.0)[:, None, :]) @ vectors.transpose(1, 2)
        self.related = (torch.cat(columns) if columns else torch.zeros(0, dtype=torch.int64, device=device))
        self.cross = (torch.cat(cross).to(torch.float32) if cross
                      else torch.zeros((0, traits * rank), dtype=torch.float32, device=device))
        self.rank = rank
        # U = product x SD / c1.
        self.u_scale = torch.as_tensor(model.sd / model.c1, **t)
        self._positions = None

    def at_positions(self, positions):
        """This plan for calls laid out as whole rows: sample i's column is positions[i]."""
        import copy
        import torch
        placed = copy.copy(self)
        placed._positions = np.asarray(positions, dtype=np.int64)
        placed.related = torch.as_tensor(placed._positions, device=self.related.device)[self.related]
        if self.base is not None:
            placed.base = self.base.at_positions(positions)
        return placed

    def correct(self, centered, sum_squares, projections, products, phenotype_ss, variant_df,
                beta, t, *, calls_observed=None, missing_products=None):
        """Replace every trait's t and beta by z and BETA of the exact score test; return the (chunk, K) pair df."""
        import torch
        products = missing_products if products is None else products    # (chunk, K): traits is every trait
        chunk, traits, rank = centered.shape[0], self.n_traits, self.rank
        ss = sum_squares.double()[:, None].expand(chunk, traits).clone()      # sum_S g^2
        u = projections.double()[:, None, :].expand(chunk, traits, rank).clone()   # Z_S' g
        if self.base is None:
            pair_df = variant_df.to(torch.float32)[:, None].expand(chunk, traits).clone()
        else:
            missing = torch.as_tensor(self.base.traits, device=centered.device)
            pair_df, kept_ss, kept_u = self.base.correct(
                centered, sum_squares, projections, None, phenotype_ss, variant_df, beta, t,
                calls_observed=calls_observed, missing_products=products.index_select(1, missing), subset_sums=True)
            ss.index_copy_(1, missing, kept_ss)
            u.index_copy_(1, missing, kept_u)
        a = self.w[None, :] * ss                                               # g' Sigma^-1 g
        b = self.w[None, :, None] * u                                          # Z' Sigma^-1 g
        if self.related.numel():
            calls = centered.index_select(1, self.related)                     # (chunk, related)
            b += (calls @ self.cross.to(calls.dtype)).double().view(chunk, traits, rank)
            widest = max(g['count'] * g['size'] * g['size'] for g in self.groups)
            step = max(1, PRODUCT_CELLS // widest)
            for first in range(0, chunk, step):
                part = calls[first:first + step]
                for g in self.groups:
                    block = part[:, g['rows']].view(part.shape[0], g['count'], g['size'])
                    pairs = (block[..., :, None] * block[..., None, :]).reshape(part.shape[0], -1)
                    a[first:first + step] += (pairs @ g['blocks'].to(pairs.dtype)).double()
        v = a - torch.einsum('ckr,krs,cks->ck', b, self.cov, b)               # g' P g
        score = products.double() * self.u_scale[None, :]                      # g' P y
        valid = (v > 1e-10 * a.abs().clamp_min(1e-300)) & (pair_df > 0)
        safe = torch.where(valid, v, torch.ones_like(v))
        nan = torch.tensor(float('nan'), dtype=torch.float64, device=centered.device)
        t.copy_(torch.where(valid, score / torch.sqrt(safe), nan).to(t.dtype))
        beta.copy_(torch.where(valid, score / safe, nan).to(beta.dtype))
        return pair_df
