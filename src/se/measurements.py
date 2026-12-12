"""Measurement layer: what SCADA would see, and the functions that predict it.

Every measurement is a scalar function ``h_k(x)`` of the state vector

    x = [theta_2 ... theta_n, V_1 ... V_n]        (2n - 1 = 27 states)

where the angle of the reference (slack) bus is fixed at zero.

Four families are modelled, all in per unit on the 100 MVA base:

``V``   bus voltage magnitude                       (usually the best measured)
``P``/``Q`` net injection at a bus (generation - load)
``Pf``/``Qf``  active/reactive flow at the *from* end of a branch
``Pt``/``Qt``  active/reactive flow at the *to* end of a branch

Real telemetry is noisy and incomplete.  ``synthetic_measurements`` builds a
measurement set from a solved power flow and adds Gaussian noise with a fixed
seed, so every number in this repo can be reproduced exactly.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import case14
from .network import build_ybus

N_STATE = 2 * case14.N_BUS - 1
ANGLE_SLICE = slice(0, case14.N_BUS - 1)
VM_SLICE = slice(case14.N_BUS - 1, N_STATE)

#: Default telemetry accuracy (1 sigma), in pu / MW / MVar on the 100 MVA base.
DEFAULT_SIGMA = {
    "V": 0.004,      # 0.4 % of nominal voltage
    "P": 0.010,      # 1 MW
    "Q": 0.010,      # 1 MVar
    "Pf": 0.010,
    "Qf": 0.010,
    "Pt": 0.010,
    "Qt": 0.010,
}


@dataclass(frozen=True)
class Measurement:
    """One scalar telemetry channel."""

    kind: str                 # 'V', 'P', 'Q', 'Pf', 'Qf', 'Pt', 'Qt'
    bus: int | None = None    # 1-based bus, for 'V', 'P', 'Q'
    branch: int | None = None # 1-based branch index, for flow measurements
    value: float = 0.0        # measured value, pu
    sigma: float = 0.01       # standard deviation, pu

    @property
    def label(self) -> str:
        if self.bus is not None:
            return f"{self.kind}@{self.bus}"
        return f"{self.kind}@{self.branch}"


@dataclass
class MeasurementSet:
    items: list[Measurement] = field(default_factory=list)
    name: str = "custom"

    def __len__(self) -> int:
        return len(self.items)

    @property
    def z(self) -> np.ndarray:
        return np.array([m.value for m in self.items], dtype=float)

    @property
    def sigma(self) -> np.ndarray:
        return np.array([m.sigma for m in self.items], dtype=float)

    @property
    def weights(self) -> np.ndarray:
        return 1.0 / self.sigma**2

    def count(self, kind: str) -> int:
        return sum(1 for m in self.items if m.kind == kind)

    def summary(self) -> dict:
        return {
            "name": self.name,
            "measurements": len(self.items),
            "by_kind": {k: self.count(k) for k in ("V", "P", "Q", "Pf", "Qf", "Pt", "Qt")},
        }


class Network:
    """Cached network constants shared by the prediction functions."""

    def __init__(self) -> None:
        self.ybus = build_ybus()
        self.g = self.ybus.real
        self.b = self.ybus.imag
        self.branches = case14.branches()
        self.slack = case14.slack_bus() - 1
        self.n = case14.N_BUS

    # -- state helpers -----------------------------------------------------
    def unpack(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """State vector -> (vm, va) arrays over all buses."""
        vm = np.asarray(x[VM_SLICE], dtype=float)
        va = np.concatenate(([0.0], np.asarray(x[ANGLE_SLICE], dtype=float)))
        return vm, va

    def pack(self, vm: np.ndarray, va: np.ndarray) -> np.ndarray:
        return np.concatenate([va[1:], vm])

    def branch_params(self, index: int):
        br = self.branches[index - 1]
        z = complex(br.r, br.x)
        y = 1.0 / z
        return br.fbus - 1, br.tbus - 1, y.real, y.imag, br.b / 2.0, br.ratio

    # -- prediction --------------------------------------------------------
    def predict(self, x: np.ndarray, meas: MeasurementSet) -> np.ndarray:
        vm, va = self.unpack(x)
        ang = va[:, None] - va[None, :]
        p_inj = vm * np.sum(vm[None, :] * (self.g * np.cos(ang) + self.b * np.sin(ang)), axis=1)
        q_inj = vm * np.sum(vm[None, :] * (self.g * np.sin(ang) - self.b * np.cos(ang)), axis=1)
        out = np.empty(len(meas), dtype=float)
        for k, m in enumerate(meas.items):
            if m.kind == "V":
                out[k] = vm[m.bus - 1]
            elif m.kind == "P":
                out[k] = p_inj[m.bus - 1]
            elif m.kind == "Q":
                out[k] = q_inj[m.bus - 1]
            else:
                i, j, g, b, bc, t = self.branch_params(m.branch)
                vi, vj = vm[i], vm[j]
                c, s = np.cos(ang[i, j]), np.sin(ang[i, j])
                if m.kind == "Pf":
                    out[k] = vi * vi * g / t**2 - vi * vj / t * (g * c + b * s)
                elif m.kind == "Qf":
                    out[k] = -vi * vi * (b + bc) / t**2 - vi * vj / t * (g * s - b * c)
                elif m.kind == "Pt":
                    out[k] = vj * vj * g - vi * vj / t * (g * c - b * s)
                elif m.kind == "Qt":
                    out[k] = -vj * vj * (b + bc) + vi * vj / t * (g * s + b * c)
                else:  # pragma: no cover - guarded by the Measurement constructor use
                    raise ValueError(f"unknown measurement kind {m.kind!r}")
        return out

    def jacobian(self, x: np.ndarray, meas: MeasurementSet) -> np.ndarray:
        """Analytic d h / d x, shape (n_measurements, 27)."""
        vm, va = self.unpack(x)
        n = self.n
        ang = va[:, None] - va[None, :]
        p_inj = vm * np.sum(vm[None, :] * (self.g * np.cos(ang) + self.b * np.sin(ang)), axis=1)
        q_inj = vm * np.sum(vm[None, :] * (self.g * np.sin(ang) - self.b * np.cos(ang)), axis=1)
        h = np.zeros((len(meas), N_STATE))
        for k, m in enumerate(meas.items):
            if m.kind == "V":
                h[k, n - 1 + m.bus - 1] = 1.0
            elif m.kind in ("P", "Q"):
                i = m.bus - 1
                for j in range(n):
                    if j != i:
                        if m.kind == "P":
                            h[k, j - 1] = vm[i] * vm[j] * (self.g[i, j] * np.sin(ang[i, j]) - self.b[i, j] * np.cos(ang[i, j]))
                            h[k, n - 1 + j] = vm[i] * (self.g[i, j] * np.cos(ang[i, j]) + self.b[i, j] * np.sin(ang[i, j]))
                        else:
                            h[k, j - 1] = -vm[i] * vm[j] * (self.g[i, j] * np.cos(ang[i, j]) + self.b[i, j] * np.sin(ang[i, j]))
                            h[k, n - 1 + j] = vm[i] * (self.g[i, j] * np.sin(ang[i, j]) - self.b[i, j] * np.cos(ang[i, j]))
                    elif j != self.slack:
                        if m.kind == "P":
                            h[k, j - 1] = -q_inj[i] - self.b[i, i] * vm[i] ** 2
                        else:
                            h[k, j - 1] = p_inj[i] - self.g[i, i] * vm[i] ** 2
                if m.kind == "P":
                    h[k, n - 1 + i] = p_inj[i] / vm[i] + self.g[i, i] * vm[i]
                else:
                    h[k, n - 1 + i] = q_inj[i] / vm[i] - self.b[i, i] * vm[i]
            else:
                i, j, g, b, bc, t = self.branch_params(m.branch)
                vi, vj = vm[i], vm[j]
                c, s = np.cos(ang[i, j]), np.sin(ang[i, j])
                if m.kind == "Pf":
                    dpi = vi * vj / t * (g * s - b * c)
                    dvi = 2 * vi * g / t**2 - vj / t * (g * c + b * s)
                    dvj = -vi / t * (g * c + b * s)
                elif m.kind == "Qf":
                    dpi = -vi * vj / t * (g * c + b * s)
                    dvi = -2 * vi * (b + bc) / t**2 - vj / t * (g * s - b * c)
                    dvj = -vi / t * (g * s - b * c)
                elif m.kind == "Pt":
                    dpi = vi * vj / t * (g * s + b * c)
                    dvi = -vj / t * (g * c - b * s)
                    dvj = 2 * vj * g - vi / t * (g * c - b * s)
                elif m.kind == "Qt":
                    dpi = vi * vj / t * (g * c - b * s)
                    dvi = vj / t * (g * s + b * c)
                    dvj = -2 * vj * (b + bc) + vi / t * (g * s + b * c)
                else:  # pragma: no cover
                    raise ValueError(f"unknown measurement kind {m.kind!r}")
                if i != self.slack:
                    h[k, i - 1] = dpi
                if j != self.slack:
                    h[k, j - 1] = -dpi
                h[k, n - 1 + i] = dvi
                h[k, n - 1 + j] = dvj
        return h

    def numerical_jacobian(self, x: np.ndarray, meas: MeasurementSet, step: float = 1e-6) -> np.ndarray:
        """Central-difference Jacobian, used only to check the analytic one."""
        h = np.zeros((len(meas), N_STATE))
        for k in range(N_STATE):
            dx = np.zeros(N_STATE)
            dx[k] = step
            h[:, k] = (self.predict(x + dx, meas) - self.predict(x - dx, meas)) / (2 * step)
        return h


# -- measurement-set builders ---------------------------------------------

def _bus_measurements(kind: str, buses: list[int], vm: np.ndarray, va: np.ndarray,
                      net: Network, sigma: dict) -> list[Measurement]:
    x = net.pack(vm, va)
    out = []
    for b in buses:
        m = Measurement(kind=kind, bus=b, value=0.0, sigma=sigma[kind])
        out.append(m)
    tmp = MeasurementSet(out)
    values = net.predict(x, tmp)
    return [Measurement(kind=m.kind, bus=m.bus, value=float(v), sigma=m.sigma)
            for m, v in zip(out, values)]


def _flow_measurements(kinds: list[str], branches: list[int], vm: np.ndarray, va: np.ndarray,
                       net: Network, sigma: dict) -> list[Measurement]:
    x = net.pack(vm, va)
    out = [Measurement(kind=k, branch=br, value=0.0, sigma=sigma[k]) for br in branches for k in kinds]
    values = net.predict(x, MeasurementSet(out))
    return [Measurement(kind=m.kind, branch=m.branch, value=float(v), sigma=m.sigma)
            for m, v in zip(out, values)]


#: Standard SCADA-like set: 53 channels for 27 states (redundancy 26).
STANDARD_V_BUSES = [1, 2, 3, 4, 6, 8, 9, 12, 14]
STANDARD_INJ_BUSES = [2, 3, 4, 6, 7, 8, 9, 10, 11, 13]
STANDARD_FLOW_BRANCHES = [1, 2, 4, 5, 7, 9, 10, 12, 14, 16, 17, 19]

#: Telemetry lost over the 10..14 area: every channel that could see those buses
#: is removed (including the injections at the 6 and 9 boundary buses, which are
#: functions of the neighbouring voltages). 33 channels, 17 observable states.
PARTIAL_V_BUSES = [1, 2, 3, 4, 6, 8, 9]
PARTIAL_INJ_BUSES = [2, 3, 4, 7, 8]
PARTIAL_FLOW_BRANCHES = [1, 2, 4, 5, 7, 9, 10, 14]


def true_measurements(vm: np.ndarray, va: np.ndarray, net: Network | None = None,
                      sigma: dict | None = None) -> dict[str, MeasurementSet]:
    """Noise-free measurement sets built from a solved operating point."""
    net = net or Network()
    sigma = {**DEFAULT_SIGMA, **(sigma or {})}
    standard = MeasurementSet(
        _bus_measurements("V", STANDARD_V_BUSES, vm, va, net, sigma)
        + _bus_measurements("P", STANDARD_INJ_BUSES, vm, va, net, sigma)
        + _bus_measurements("Q", STANDARD_INJ_BUSES, vm, va, net, sigma)
        + _flow_measurements(["Pf", "Qf"], STANDARD_FLOW_BRANCHES, vm, va, net, sigma),
        name="standard",
    )
    partial = MeasurementSet(
        _bus_measurements("V", PARTIAL_V_BUSES, vm, va, net, sigma)
        + _bus_measurements("P", PARTIAL_INJ_BUSES, vm, va, net, sigma)
        + _bus_measurements("Q", PARTIAL_INJ_BUSES, vm, va, net, sigma)
        + _flow_measurements(["Pf", "Qf"], PARTIAL_FLOW_BRANCHES, vm, va, net, sigma),
        name="partial",
    )
    return {"standard": standard, "partial": partial}


def add_noise(meas: MeasurementSet, rng: np.random.Generator,
              noise_scale: float = 1.0) -> MeasurementSet:
    """Return a copy of ``meas`` with Gaussian noise of ``noise_scale * sigma``.

    ``noise_scale = 0`` returns the noise-free set (used by the exact-recovery
    test); ``1`` is nominal telemetry accuracy.
    """
    noisy = []
    for m in meas.items:
        value = m.value if noise_scale == 0.0 else m.value + float(rng.normal(0.0, m.sigma * noise_scale))
        noisy.append(Measurement(kind=m.kind, bus=m.bus, branch=m.branch, value=value, sigma=m.sigma))
    return MeasurementSet(noisy, name=meas.name)


def synthetic_measurements(vm: np.ndarray, va: np.ndarray, *, seed: int = 20261212,
                           noise: float = 1.0, which: str = "standard",
                           net: Network | None = None) -> MeasurementSet:
    """Reproducible noisy measurement set (fixed seed -> identical numbers)."""
    sets = true_measurements(vm, va, net)
    rng = np.random.default_rng(seed)
    return add_noise(sets[which], rng=rng, noise_scale=noise)
