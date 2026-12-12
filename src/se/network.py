"""Network model: bus admittance matrix and the AC power-flow solution.

The power flow is the *reference* operating point for everything downstream:
it produces the true voltages that the measurement layer samples.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import case14


def build_ybus() -> np.ndarray:
    """Complex bus admittance matrix in pu (tap ratios included)."""
    n = case14.N_BUS
    ybus = np.zeros((n, n), dtype=complex)
    for br in case14.branches():
        f = br.fbus - 1
        t = br.tbus - 1
        z = complex(br.r, br.x)
        y_series = 1.0 / z
        y_shunt = 1j * br.b / 2.0
        tap = br.ratio * np.exp(1j * np.deg2rad(br.shift_deg))
        ybus[f, f] += (y_series + y_shunt) / abs(tap) ** 2
        ybus[t, t] += y_series + y_shunt
        ybus[f, t] += -y_series / np.conj(tap)
        ybus[t, f] += -y_series / tap
    for i, ysh in enumerate(case14.shunt_pu()):
        ybus[i, i] += ysh
    return ybus


@dataclass
class PowerFlowResult:
    vm: np.ndarray      # pu, bus magnitude
    va: np.ndarray      # rad, bus angle
    p_inj: np.ndarray   # pu, net injection at each bus
    q_inj: np.ndarray
    iterations: int
    converged: bool
    mismatch: float


def _injections(ybus: np.ndarray, vm: np.ndarray, va: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    v = vm * np.exp(1j * va)
    s = v * np.conj(ybus @ v)
    return s.real, s.imag


def solve_power_flow(
    ybus: np.ndarray | None = None,
    *,
    p_spec: np.ndarray | None = None,
    q_spec: np.ndarray | None = None,
    vm_set: np.ndarray | None = None,
    tol: float = 1e-10,
    max_iter: int = 30,
) -> PowerFlowResult:
    """Polar Newton-Raphson power flow.

    ``p_spec`` / ``q_spec`` are *net* injections (generation minus load) in pu.
    Slack and PV magnitudes come from ``vm_set``; the slack bus is the single
    MATPOWER type-3 bus.
    """
    n = case14.N_BUS
    ybus = build_ybus() if ybus is None else ybus
    p_load, q_load = (np.asarray(x, dtype=float) for x in case14.load_pq())
    gen_p = np.zeros(n)
    for g in case14.gens():
        gen_p[g.bus - 1] += g.pg / case14.BASE_MVA
    if p_spec is None:
        p_spec = gen_p - p_load
    if q_spec is None:
        q_spec = -q_load
    if vm_set is None:
        vm_set = np.array([b.vm for b in case14.buses()], dtype=float)

    types = np.array([b.type for b in case14.buses()])
    slack = int(np.flatnonzero(types == 3)[0])
    pv = np.flatnonzero(types == 2)
    pq = np.flatnonzero(types == 1)
    p_buses = np.concatenate([pv, pq])
    q_buses = pq

    vm = vm_set.copy()
    va = np.zeros(n)
    converged = False
    it = 0
    mismatch = np.inf
    for it in range(1, max_iter + 1):
        p_calc, q_calc = _injections(ybus, vm, va)
        dp = p_spec[p_buses] - p_calc[p_buses]
        dq = q_spec[q_buses] - q_calc[q_buses]
        mismatch = max(np.abs(dp).max(), np.abs(dq).max())
        if mismatch < tol:
            converged = True
            break
        g = ybus.real
        b = ybus.imag
        ang = va[:, None] - va[None, :]
        j11 = np.zeros((len(p_buses), len(p_buses)))
        j12 = np.zeros((len(p_buses), len(q_buses)))
        j21 = np.zeros((len(q_buses), len(p_buses)))
        j22 = np.zeros((len(q_buses), len(q_buses)))
        for a, i in enumerate(p_buses):
            for c, k in enumerate(p_buses):
                if i == k:
                    j11[a, c] = -q_calc[i] - b[i, i] * vm[i] ** 2
                else:
                    j11[a, c] = vm[i] * vm[k] * (g[i, k] * np.sin(ang[i, k]) - b[i, k] * np.cos(ang[i, k]))
            for c, k in enumerate(q_buses):
                if i == k:
                    j12[a, c] = p_calc[i] / vm[i] + g[i, i] * vm[i]
                else:
                    j12[a, c] = vm[i] * (g[i, k] * np.cos(ang[i, k]) + b[i, k] * np.sin(ang[i, k]))
        for a, i in enumerate(q_buses):
            for c, k in enumerate(p_buses):
                if i == k:
                    j21[a, c] = p_calc[i] - g[i, i] * vm[i] ** 2
                else:
                    j21[a, c] = -vm[i] * vm[k] * (g[i, k] * np.cos(ang[i, k]) + b[i, k] * np.sin(ang[i, k]))
            for c, k in enumerate(q_buses):
                if i == k:
                    j22[a, c] = q_calc[i] / vm[i] - b[i, i] * vm[i]
                else:
                    j22[a, c] = vm[i] * (g[i, k] * np.sin(ang[i, k]) - b[i, k] * np.cos(ang[i, k]))
        jac = np.block([[j11, j12], [j21, j22]])
        rhs = np.concatenate([dp, dq])
        dx = np.linalg.solve(jac, rhs)
        va[p_buses] += dx[: len(p_buses)]
        vm[q_buses] += dx[len(p_buses):]
    p_inj, q_inj = _injections(ybus, vm, va)
    return PowerFlowResult(vm, va, p_inj, q_inj, it, converged, float(mismatch))


def reference_operating_point() -> PowerFlowResult:
    """The reference solution every experiment in this repo starts from."""
    res = solve_power_flow()
    if not res.converged:
        raise RuntimeError("reference power flow did not converge")
    return res
