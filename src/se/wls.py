"""Weighted least squares state estimation.

The estimator answers a different question from the power flow:

    power flow      -> given injections and setpoints, where does the network settle?
    state estimation -> given noisy, redundant, possibly incomplete telemetry,
                        what is the most likely operating point?

It solves

    min_x  J(x) = (z - h(x))^T W (z - h(x)),      W = diag(1 / sigma_i^2)

by Gauss-Newton: at each iteration the measurement functions are linearised,
H = dh/dx, and the normal equations

    (H^T W H) dx = H^T W (z - h(x))

give the step.  Because the measurements outnumber the 27 states, the solution
is over-determined and noise is averaged out; the price is that the problem is
only solvable when the measurement set makes every state *observable*.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import measurements as M
from .measurements import MeasurementSet, Network, N_STATE

#: Singular values below this fraction of the largest one count as zero when
#: the observability rank is computed on the column-normalised Jacobian.
RANK_TOL = 1e-8


class NotObservableError(RuntimeError):
    """Raised when the measurement set cannot determine every state."""

    def __init__(self, rank: int, n_states: int, unobservable_buses: list[int],
                 n_measurements: int) -> None:
        self.rank = rank
        self.n_states = n_states
        self.unobservable_buses = unobservable_buses
        self.n_measurements = n_measurements
        buses = ", ".join(str(b) for b in unobservable_buses) or "none"
        super().__init__(
            f"measurement set is not observable: rank(Jacobian) = {rank} < {n_states} states "
            f"with {n_measurements} measurements; unobservable buses: {buses}"
        )


@dataclass
class Observability:
    rank: int
    n_states: int
    n_measurements: int
    unobservable_buses: list[int]
    condition_number: float
    singular_values: np.ndarray = field(repr=False, default_factory=lambda: np.array([]))

    @property
    def observable(self) -> bool:
        return self.rank == self.n_states

    @property
    def redundancy(self) -> int:
        return self.n_measurements - self.n_states


def check_observability(net: Network, meas: MeasurementSet, x0: np.ndarray | None = None) -> Observability:
    """Numerical observability test: rank of the measurement Jacobian.

    A state that no measurement can see shows up as a zero singular value.
    The right singular vectors of those zero directions say which buses are
    free to move without changing any measurement.
    """
    if x0 is None:
        x0 = flat_start()
    h = net.jacobian(x0, meas)
    col = np.linalg.norm(h, axis=0)
    col[col == 0.0] = 1.0
    h_scaled = h / col
    _, s, vt = np.linalg.svd(h_scaled)
    tol = RANK_TOL * (s[0] if s.size else 1.0)
    rank = int(np.sum(s > tol))
    buses: set[int] = set()
    for v in vt[rank:]:
        angles = np.concatenate(([0.0], v[: M.N_STATE - M.case14.N_BUS]))
        magnitudes = v[M.N_STATE - M.case14.N_BUS:]
        participation = np.maximum(np.abs(angles), np.abs(magnitudes))
        buses.update(int(i) + 1 for i in np.flatnonzero(participation > 0.05))
    cond = float(s[0] / s[rank - 1]) if rank else float("inf")
    return Observability(rank=rank, n_states=N_STATE, n_measurements=len(meas),
                         unobservable_buses=sorted(buses), condition_number=cond,
                         singular_values=s)


def flat_start() -> np.ndarray:
    """Flat start: every voltage 1.0 pu at 0 degree, as an operator would guess."""
    x = np.zeros(N_STATE)
    x[M.VM_SLICE] = 1.0
    return x


@dataclass
class EstimationResult:
    vm: np.ndarray
    va: np.ndarray
    iterations: int
    converged: bool
    objective: float                 # J at the solution
    normalized_residuals: np.ndarray
    max_abs_residual: float          # largest |z - h(x)| in pu
    observability: Observability
    history: list[float] = field(default_factory=list)
    state: np.ndarray = field(repr=False, default_factory=lambda: np.array([]))

    @property
    def max_residual_sigma(self) -> float:
        return float(np.max(np.abs(self.normalized_residuals))) if len(self.normalized_residuals) else 0.0


def estimate(
    meas: MeasurementSet,
    *,
    net: Network | None = None,
    x0: np.ndarray | None = None,
    tol: float = 1e-9,
    max_iter: int = 30,
    raise_on_unobservable: bool = True,
) -> EstimationResult:
    """Run the WLS estimator on a measurement set.

    Raises :class:`NotObservableError` when the Jacobian is rank deficient, so
    an unobservable case fails loudly instead of returning plausible nonsense.
    """
    net = net or Network()
    obs = check_observability(net, meas, x0)
    if not obs.observable:
        if raise_on_unobservable:
            raise NotObservableError(obs.rank, obs.n_states, obs.unobservable_buses, obs.n_measurements)
    x = flat_start() if x0 is None else np.asarray(x0, dtype=float).copy()
    w = meas.weights
    z = meas.z
    history: list[float] = []
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        r = z - net.predict(x, meas)
        h = net.jacobian(x, meas)
        j_val = float(r @ (w * r))
        history.append(j_val)
        gain = h.T @ (w[:, None] * h)
        rhs = h.T @ (w * r)
        try:
            dx = np.linalg.solve(gain, rhs)
        except np.linalg.LinAlgError:
            dx = np.linalg.lstsq(gain, rhs, rcond=None)[0]
        x = x + dx
        if np.max(np.abs(dx)) < tol:
            converged = True
            break
    r = z - net.predict(x, meas)
    history.append(float(r @ (w * r)))
    vm, va = net.unpack(x)
    return EstimationResult(
        vm=vm,
        va=va,
        iterations=it,
        converged=converged,
        objective=history[-1],
        normalized_residuals=r / meas.sigma,
        max_abs_residual=float(np.max(np.abs(r))),
        observability=obs,
        history=history,
        state=x,
    )


def compare_with_reference(res: EstimationResult, vm_ref: np.ndarray, va_ref: np.ndarray) -> dict:
    """Error metrics against the true operating point."""
    d_vm = res.vm - vm_ref
    d_va = np.rad2deg(res.va - va_ref)
    return {
        "max_dv_pu": float(np.max(np.abs(d_vm))),
        "max_dtheta_deg": float(np.max(np.abs(d_va))),
        "rms_dv_pu": float(np.sqrt(np.mean(d_vm**2))),
        "rms_dtheta_deg": float(np.sqrt(np.mean(d_va**2))),
        "mean_dv_pu": float(np.mean(np.abs(d_vm))),
        "mean_dtheta_deg": float(np.mean(np.abs(d_va))),
    }
