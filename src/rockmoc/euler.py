"""2-D planar / axisymmetric compressible solver for jets and inlets.

Finite volume on a uniform grid: MUSCL-minmod on primitives, HLLC flux (Toro), SSP-RK2.
Two calorically perfect gases mixed by a passive jet-fraction scalar Y (hot/foreign jets).
Solid cells (staircase immersed walls) take a slip-wall flux on their faces.
Turbulence (optional): thin-shear-layer mixing-length model
  μ_t = ρ (κ_l δ)² |∂u/∂r| Φ(M_c),  κ_l = 0.08 round jet / 0.098 plane (Wilcox),
  δ = local 10–90 % velocity width,  Φ = 0.23 + 0.77 exp(−3.4 M_c²) (convective-Mach growth
  suppression, Langley-curve fit),  Pr_t = 0.9, Sc_t = 0.7.
Units: ambient R = 1; the caller fixes the scales. ``bc(P)`` fills the 2-cell ghost layer
of the padded primitive array P = [ρ, u, v, p, Y] (shape 5 × (nx+4) × (nr+4)).

ponytail: thin-shear-layer stresses only (no ∂/∂x viscous terms, no hoop stress); staircase
walls are first order. Upgrade path: full Navier–Stokes stresses, cut cells.
"""

from __future__ import annotations

import numpy as np


class Mix:
    """Ambient gas (R = 1, γ_a) + jet gas (R_j, γ_j), mixed by mass fraction Y."""

    def __init__(self, ga: float = 1.4, gj: float | None = None, Rj: float = 1.0):
        gj = ga if gj is None else gj
        self.Ra, self.Rj = 1.0, Rj
        self.cpa, self.cpj = ga / (ga - 1), gj * Rj / (gj - 1)

    def gR(self, Y):
        R = Y * self.Rj + (1 - Y) * self.Ra
        cp = Y * self.cpj + (1 - Y) * self.cpa
        return cp / (cp - R), R, cp


def prim(Q, mix):
    r = Q[0]
    u, v, Y = Q[1] / r, Q[2] / r, np.clip(Q[4] / r, 0, 1)
    g = mix.gR(Y)[0]
    return np.array([r, u, v, (g - 1) * (Q[3] - 0.5 * r * (u * u + v * v)), Y])


def cons(W, mix):
    r, u, v, p, Y = W
    g = mix.gR(Y)[0]
    return np.array([r, r * u, r * v, p / (g - 1) + 0.5 * r * (u * u + v * v), r * Y])


def _minmod(a, b):
    return np.where(a * b > 0, np.sign(a) * np.minimum(abs(a), abs(b)), 0.0)


def hllc(WL, WR, n, mix):
    """HLLC flux normal to axis n (0 = x, 1 = r)."""
    ti = 2 if n == 0 else 1  # tangential velocity index

    def parts(W):
        r, p, Y = W[0], W[3], W[4]
        un = W[1 + n]
        g = mix.gR(Y)[0]
        U = cons(W, mix)
        F = U * un
        F[1 + n] += p
        F[3] += p * un
        return U, F, un, np.sqrt(g * p / r)

    UL, FL, uL, cL = parts(WL)
    UR, FR, uR, cR = parts(WR)
    rL, rR, pL, pR = WL[0], WR[0], WL[3], WR[3]
    SL, SR = np.minimum(uL - cL, uR - cR), np.maximum(uL + cL, uR + cR)
    den = rL * (SL - uL) - rR * (SR - uR)
    Ss = (pR - pL + rL * uL * (SL - uL) - rR * uR * (SR - uR)) / np.where(
        abs(den) < 1e-14, 1e-14, den
    )

    def star(W, U, S, u):
        f = W[0] * (S - u) / (S - Ss)
        Us = np.empty_like(U)
        Us[0] = f
        Us[1 + n] = f * Ss
        Us[ti] = f * W[ti]
        Us[3] = f * (U[3] / W[0] + (Ss - u) * (Ss + W[3] / (W[0] * (S - u))))
        Us[4] = f * W[4]
        return Us

    FsL = FL + SL * (star(WL, UL, SL, uL) - UL)
    FsR = FR + SR * (star(WR, UR, SR, uR) - UR)
    return np.where(SL >= 0, FL, np.where(Ss >= 0, FsL, np.where(SR > 0, FsR, FR)))


def solve(
    W0,
    dx,
    dr,
    bc,
    *,
    mix=None,
    axisym=True,
    solid=None,
    turb=False,
    kl=0.08,
    t_end=1.0,
    cfl=0.4,
    tol=1e-4,
    min_steps=200,
    max_steps=200000,
):
    """March to steady state (L2 density residual < ``tol``) or ``t_end``; return W, info."""
    mix = mix or Mix()
    nx, nr = W0.shape[1:]
    rc = (np.arange(nr) + 0.5) * dr if axisym else np.ones(nr)
    rf = np.arange(nr + 1) * dr if axisym else np.ones(nr + 1)
    solid = np.zeros((nx, nr), bool) if solid is None else solid
    Sp = np.pad(solid, 2, constant_values=False)
    nbx = Sp[1:-3, 2:-2] | Sp[3:-1, 2:-2] | Sp[2:-2, 2:-2]  # cells next to a wall: first order
    nbr = Sp[2:-2, 1:-3] | Sp[2:-2, 3:-1] | Sp[2:-2, 2:-2]
    fx, fr = solid[:-1] ^ solid[1:], solid[:, :-1] ^ solid[:, 1:]
    Q = cons(W0, mix)

    def rhs(Q):
        W = prim(Q, mix)
        P = np.pad(W, ((0, 0), (2, 2), (2, 2)), mode="edge")
        bc(P)
        F = []
        for n in (0, 1):
            d = np.diff(P, axis=1 + n)
            if n == 0:
                s = _minmod(d[:, :-1, 2:-2], d[:, 1:, 2:-2])  # cells 1..nx+2
                s[:, 1:-1] *= ~nbx
                WL, WR = (
                    P[:, 1 : nx + 2, 2:-2] + 0.5 * s[:, :-1],
                    P[:, 2 : nx + 3, 2:-2] - 0.5 * s[:, 1:],
                )
            else:
                s = _minmod(d[:, 2:-2, :-1], d[:, 2:-2, 1:])
                s[:, :, 1:-1] *= ~nbr
                WL, WR = (
                    P[:, 2:-2, 1 : nr + 2] + 0.5 * s[:, :, :-1],
                    P[:, 2:-2, 2 : nr + 3] - 0.5 * s[:, :, 1:],
                )
            for X in (WL, WR):
                X[0] = np.maximum(X[0], 1e-8)
                X[3] = np.maximum(X[3], 1e-8)
            Fn = hllc(WL, WR, n, mix)
            m, pw = (
                (fx, np.where(solid[:-1], W[3][1:], W[3][:-1]))
                if n == 0
                else (fr, np.where(solid[:, :-1], W[3][:, 1:], W[3][:, :-1]))
            )
            inner = Fn[:, 1:-1] if n == 0 else Fn[:, :, 1:-1]
            inner[:, m] = 0.0
            inner[1 + n][m] = pw[m]
            F.append(Fn)
        Fx, Fr = F
        dQ = -(Fx[:, 1:] - Fx[:, :-1]) / dx - (rf[1:] * Fr[:, :, 1:] - rf[:-1] * Fr[:, :, :-1]) / (
            rc * dr
        )
        if axisym:
            dQ[2] += W[3] / rc
        nu = 0.0
        if turb:
            nu = _turb(W, dQ, dr, rc, rf, kl, mix, solid)
        dQ[:, solid] = 0.0
        return dQ, W, nu

    t, it, hist, r0 = 0.0, 0, [], None
    while t < t_end and it < max_steps:
        k1, W, nu = rhs(Q)
        c = np.sqrt(mix.gR(W[4])[0] * W[3] / W[0])
        dt = cfl / ((abs(W[1]) + c) / dx + (abs(W[2]) + c) / dr)[~solid].max()
        dt = min(dt, 0.25 * dr**2 / max(nu, 1e-30))
        Q1 = Q + dt * k1
        Q = 0.5 * (Q + Q1 + dt * rhs(Q1)[0])
        t += dt
        it += 1
        res = float(np.sqrt(np.mean(k1[0][~solid] ** 2)))
        r0 = r0 or res
        hist.append(res / r0)
        if not np.isfinite(Q).all():
            raise FloatingPointError(f"euler.solve diverged at step {it}")
        if it > min_steps and hist[-1] < tol:
            break
    return prim(Q, mix), {
        "steps": it,
        "t": t,
        "residual": np.array(hist),
        "converged": hist[-1] < tol,
    }


def _turb(W, dQ, dr, rc, rf, kl, mix, solid):
    r, u, _, p, Y = W
    g, R, cp = mix.gR(Y)
    T = p / (r * R)
    umax, umin = u.max(1, keepdims=True), u.min(1, keepdims=True)
    f = (u - umin) / np.maximum(umax - umin, 1e-12)
    delta = dr * ((f > 0.1) & (f < 0.9)).sum(1, keepdims=True)
    c = np.sqrt(g * p / r)
    Mc = (umax - umin) / (c.max(1, keepdims=True) + c.min(1, keepdims=True))
    phi = 0.23 + 0.77 * np.exp(-3.4 * Mc**2)
    mut = r * (kl * delta) ** 2 * abs(np.gradient(u, dr, axis=1)) * phi
    mut[solid] = 0.0
    mf = 0.5 * (mut[:, 1:] + mut[:, :-1])
    cpf = 0.5 * (cp[:, 1:] + cp[:, :-1])
    tau = mf * np.diff(u, axis=1) / dr
    q = mf * cpf / 0.9 * np.diff(T, axis=1) / dr
    jy = mf / 0.7 * np.diff(Y, axis=1) / dr
    uf = 0.5 * (u[:, 1:] + u[:, :-1])
    z = np.zeros((u.shape[0], 1))
    for k, G in ((1, tau), (3, uf * tau + q), (4, jy)):
        G = np.hstack([z, G, z])
        dQ[k] += (rf[1:] * G[:, 1:] - rf[:-1] * G[:, :-1]) / (rc * dr)
    return float((mut / r).max() / 0.7)
