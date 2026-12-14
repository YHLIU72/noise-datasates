"""Batch modal duct network with pressure projection and Schur reduction.

The network template is built once per geometry/cross-section/mode-cutoff
combination and evaluated at an array of frequencies with batched linear
algebra.  This preserves the full nodal mode-matching model while making the
4 Hz / adaptive-grid production sweep tractable on a workstation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from ..kernel import (
    mode_list, centered_overlap, duct_Y, resistance_Y, passive, herm,
)


@dataclass
class _EdgeSpec:
    kind: str                     # "duct" or "resistance"
    P: np.ndarray
    ids: np.ndarray
    wh: tuple
    L: float = 0.0
    rho: float = 1.2
    c: float = 343.0
    loss: float = 0.02
    rho_eff: float | None = None
    K_eff: complex | None = None
    R: float = 0.0
    mn: np.ndarray | None = None


@dataclass
class _TermSpec:
    node: str
    ids: np.ndarray
    Z_fn: object
    h_fn: object = None


class DuctNetworkTemplate:
    """Precomputed topology/overlap template for a nodal modal duct network."""

    def __init__(self, sections: dict, fmax: float, c: float,
                 margin: float = 1.0, loss: float = 0.02):
        self.sections = {k: tuple(map(float, v)) for k, v in sections.items()}
        self.fmax = float(fmax)
        self.c = float(c)
        self.margin = float(margin)
        self.default_loss = float(loss)
        self.mn = {k: mode_list(v, self.fmax, self.c, self.margin)
                   for k, v in self.sections.items()}
        self.mn_arr = {k: np.asarray(v, int) for k, v in self.mn.items()}
        self.ix = {}
        n = 0
        for k, m in self.mn.items():
            self.ix[k] = np.arange(n, n + len(m))
            n += len(m)
        self.n = n
        self.edges: list[_EdgeSpec] = []
        self.terminals: list[_TermSpec] = []

    def _overlap_piece(self, node: str, wh, mn) -> np.ndarray:
        return centered_overlap(self.sections[node], self.mn[node], wh, mn)

    def add_duct(self, a: str, b: str, wh, L: float, rho: float, c: float,
                 loss: float | None = None, rho_eff=None, K_eff=None,
                 edge_mn=None, margin: float | None = None):
        wh = tuple(map(float, wh))
        m = float(self.margin if margin is None else margin)
        mn_list = mode_list(wh, self.fmax, self.c, m) if edge_mn is None else edge_mn
        mn = np.asarray(mn_list, int)
        Pa = self._overlap_piece(a, wh, mn)
        Pb = self._overlap_piece(b, wh, mn)
        from scipy.linalg import block_diag
        P = block_diag(Pa, Pb)
        ids = np.r_[self.ix[a], self.ix[b]]
        self.edges.append(_EdgeSpec(
            kind="duct", P=P, ids=ids, wh=wh, L=float(L), rho=float(rho),
            c=float(c), loss=float(self.default_loss if loss is None else loss),
            rho_eff=rho_eff, K_eff=K_eff, mn=mn))

    def add_resistance(self, a: str, b: str, wh, R: float,
                       edge_mn=None, margin: float | None = None):
        if R <= 0:
            raise ValueError("resistance must be positive")
        wh = tuple(map(float, wh))
        m = float(self.margin if margin is None else margin)
        mn_list = mode_list(wh, self.fmax, self.c, m) if edge_mn is None else edge_mn
        mn = np.asarray(mn_list, int)
        Pa = self._overlap_piece(a, wh, mn)
        Pb = self._overlap_piece(b, wh, mn)
        from scipy.linalg import block_diag
        P = block_diag(Pa, Pb)
        ids = np.r_[self.ix[a], self.ix[b]]
        self.edges.append(_EdgeSpec(
            kind="resistance", P=P, ids=ids, wh=wh, R=float(R), mn=mn))

    def add_resistance_channels(self, a: str, b: str, wh, R: float,
                                edge_mn=None, margin: float | None = None):
        """Alias used by reference-style network code."""
        return self.add_resistance(a, b, wh, R, edge_mn=edge_mn, margin=margin)

    def terminate(self, node: str, Z_fn, h_fn=None):
        """Register termination.  If h_fn is None, Z_fn(f) must return (Z,h)."""
        ids = self.ix[node]
        self.terminals.append(_TermSpec(node=node, ids=ids, Z_fn=Z_fn, h_fn=h_fn))

    def evaluate(self, f, B=None, root: str = "r", check_passive: bool = True):
        """Evaluate network at frequency array f.

        Returns dict with Y (Y_eff), h (mic/root-pressure), and if B is given
        J, hs, X, W matching the modal nodal reduction:
            p_other = X p_root + W s
            q_root  = Y_eff p_root + J s
            p_mic   = h p_root + hs s
        """
        farr = np.atleast_1d(np.asarray(f, float))
        if np.any(farr <= 0):
            raise ValueError("frequency must be positive")
        nf = len(farr)
        Y = np.zeros((nf, self.n, self.n), complex)
        outputs = []
        for ed in self.edges:
            if ed.kind == "duct":
                Ye = duct_Y(farr, ed.wh, ed.mn, ed.L, ed.rho, ed.c, ed.loss,
                            ed.rho_eff, ed.K_eff)
            elif ed.kind == "resistance":
                Y0 = resistance_Y(ed.R, len(ed.mn))
                Ye = np.broadcast_to(Y0[None, :, :], (nf, len(ed.mn) * 2,
                                                      len(ed.mn) * 2))
            else:  # pragma: no cover
                raise ValueError(ed.kind)
            # P.T @ Ye @ P for every frequency
            Pt = ed.P.T
            tmp = np.matmul(Pt[None, :, :], Ye)
            contrib = np.matmul(tmp, ed.P[None, :, :])
            ix = ed.ids
            Y[:, ix[:, None], ix[None, :]] += contrib
        for term in self.terminals:
            if term.h_fn is None:
                Z, h = term.Z_fn(farr)
            else:
                Z = term.Z_fn(farr)
                h = term.h_fn(farr)
            Z = np.asarray(Z, complex)
            h = np.asarray(h, complex)
            if Z.ndim == 2:
                Z = np.broadcast_to(Z[None], (nf,) + Z.shape)
            if h.ndim == 1:
                h = np.broadcast_to(h[None], (nf, h.shape[0]))
            if check_passive:
                passive(Z, "terminal impedance", batched=True)
            m = Z.shape[-1]
            if m != len(term.ids) or h.shape != (nf, m):
                raise ValueError("terminal dimension mismatch")
            Yterm = np.linalg.solve(Z, np.broadcast_to(np.eye(m), (nf, m, m)))
            ix = term.ids
            Y[:, ix[:, None], ix[None, :]] += Yterm
            # microphone transfer per unit nodal pressure at this terminal
            outputs.append((term.ids, np.matmul(h[:, None, :], Yterm)[:, 0, :]))

        ids = self.ix[root]
        oth = np.setdiff1d(np.arange(self.n), ids, assume_unique=True)
        nr = len(ids)
        X = np.zeros((nf, self.n, nr), complex)
        X[:, ids, :] = np.eye(nr)[None, :, :]
        if len(oth):
            Yoo = Y[:, oth[:, None], oth[None, :]]
            Yoi = Y[:, oth[:, None], ids[None, :]]
            X[:, oth, :] = np.linalg.solve(Yoo, -Yoi)
        # Y_eff = (Y @ X)[root, :]
        Yeff = np.matmul(Y[:, ids, :], X)
        if check_passive:
            passive(Yeff, "duct network", tol=1e-8, batched=True)
        htot = np.zeros((nf, nr), complex)
        for out_ids, a in outputs:
            htot += np.matmul(a[:, None, :], X[:, out_ids, :])[:, 0, :]
        out = dict(Y=Yeff, h=htot, X=X, ids=ids, oth=oth, nf=nf)
        if B is not None:
            B = np.asarray(B, complex)
            if B.ndim == 2:
                if B.shape[0] != self.n:
                    raise ValueError("B node dimension mismatch")
                Bf = np.broadcast_to(B[None, :, :], (nf,) + B.shape)
            elif B.ndim == 3:
                if B.shape[1] != self.n or B.shape[0] not in (1, nf):
                    raise ValueError("B batch shape mismatch")
                Bf = np.broadcast_to(B, (nf,) + B.shape[1:])
            else:
                raise ValueError("B must be (N,ns) or (nf,N,ns)")
            ns = Bf.shape[2]
            W = np.zeros((nf, self.n, ns), complex)
            if len(oth):
                Bo = Bf[:, oth, :]
                Yoo = Y[:, oth[:, None], oth[None, :]]
                W[:, oth, :] = np.linalg.solve(Yoo, Bo)
            # J = Y W - B restricted to root dofs
            YW = np.matmul(Y, W)
            J = YW[:, ids, :] - Bf[:, ids, :]
            hs = np.zeros((nf, ns), complex)
            for out_ids, a in outputs:
                hs += np.matmul(a[:, None, :], W[:, out_ids, :])[:, 0, :]
            out.update(J=J, hs=hs, W=W)
        return out


class DuctNetwork:
    """Reference-style scalar-admittance network built on the batch template."""

    def __init__(self, sections: dict, fmax: float, c: float,
                 margin: float = 1.0, loss: float = 0.02):
        self.template = DuctNetworkTemplate(sections, fmax, c, margin, loss)
        self.wh = self.template.sections
        self.mn = self.template.mn
        self.ix = self.template.ix
        self.c = c

    @property
    def Y(self):
        return None  # assembled per frequency; exposed for interface clarity

    def add(self, a, b, wh, mn, Y):
        raise NotImplementedError("use add_duct/add_resistance template API")

    def duct(self, a, b, wh, L, f, rho, c, loss=0.02, rho_eff=None, K_eff=None):
        # scalar helper retained for reference comparisons: builds one-shot template
        raise NotImplementedError("template API uses add_duct + evaluate")

    def resistance(self, a, b, wh, R):
        self.template.add_resistance(a, b, wh, R)

    def terminate(self, node, Z, h):
        # scalar Z/h -> functions over frequency
        Z = np.asarray(Z, complex)
        h = np.asarray(h, complex)
        self.template.terminate(node, lambda f: np.broadcast_to(Z[None], (len(f),) + Z.shape),
                                lambda f: np.broadcast_to(h[None], (len(f),) + h.shape))

    def reduce(self, root, B=None, f=(1000.0,)):
        out = self.template.evaluate(np.atleast_1d(np.asarray(f, float)), B=B, root=root)
        if B is None:
            return out["Y"], out["h"]
        return out["Y"], out["h"], out["J"], out["hs"], out["X"], out["W"]


class ScalarDuctNetwork:
    """Small reference-compatible scalar builder for unit tests and validation."""

    def __init__(self, sections: dict, fmax: float, c: float):
        self.wh = {k: tuple(map(float, v)) for k, v in sections.items()}
        self.fmax = float(fmax)
        self.c = float(c)
        self.mn = {k: mode_list(v, fmax, c) for k, v in self.wh.items()}
        self.ix = {}
        n = 0
        for k, m in self.mn.items():
            self.ix[k] = np.arange(n, n + len(m))
            n += len(m)
        self.n_all = n
        self._edges = []
        self._terms = []

    def add(self, a, b, wh, mn, Y):
        from scipy.linalg import block_diag
        P = block_diag(centered_overlap(self.wh[a], self.mn[a], wh, mn),
                       centered_overlap(self.wh[b], self.mn[b], wh, mn))
        ids = np.r_[self.ix[a], self.ix[b]]
        self._edges.append((P, ids, np.asarray(Y, complex)))

    def duct(self, a, b, wh, L, f, rho, c, loss=0.02, rho_eff=None, K_eff=None):
        mn = mode_list(wh, self.fmax, self.c)
        self.add(a, b, wh, mn, duct_Y(f, wh, mn, L, rho, c, loss, rho_eff, K_eff))

    def resistance(self, a, b, wh, R):
        mn = mode_list(wh, self.fmax, self.c)
        self.add(a, b, wh, mn, resistance_Y(R, len(mn)))

    def terminate(self, node, Z, h):
        Z = np.asarray(Z, complex)
        h = np.asarray(h, complex)
        Y = np.linalg.solve(Z, np.eye(len(Z)))
        self._terms.append((node, Y, h @ Y))

    def reduce(self, root, B=None):
        Y = np.zeros((self.n_all, self.n_all), complex)
        for P, ids, Ye in self._edges:
            Y[np.ix_(ids, ids)] += P.T @ Ye @ P
        outs = []
        for node, Yt, ht in self._terms:
            ids = self.ix[node]
            Y[np.ix_(ids, ids)] += Yt
            outs.append((ids, ht))
        ids = self.ix[root]
        oth = np.setdiff1d(np.arange(self.n_all), ids)
        X = np.zeros((self.n_all, len(ids)), complex)
        X[ids] = np.eye(len(ids))
        if len(oth):
            X[oth] = np.linalg.solve(Y[np.ix_(oth, oth)], -Y[np.ix_(oth, ids)])
        Yeff = (Y @ X)[ids]
        passive(Yeff, "duct network")
        h = sum((a @ X[ix] for ix, a in outs), np.zeros(len(ids), complex))
        if B is None:
            return Yeff, h
        B = np.asarray(B, complex)
        W = np.zeros_like(B)
        if len(oth):
            W[oth] = np.linalg.solve(Y[np.ix_(oth, oth)], B[oth])
        J = (Y @ W - B)[ids]
        hs = sum((a @ W[ix] for ix, a in outs), np.zeros(B.shape[1], complex))
        return Yeff, h, J, hs, X, W
