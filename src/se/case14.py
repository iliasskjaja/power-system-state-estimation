"""IEEE 14-bus test case.

Data transcribed from MATPOWER 6.0 ``case14`` (which was converted from the
IEEE Common Data Format file ``ieee14cdf.txt``):

    https://matpower.org/docs/ref/matpower6.0/case14.html

Base power 100 MVA, 60 Hz.  Bus types follow MATPOWER: 3 = slack (reference),
2 = PV, 1 = PQ.  Bus ``Bs`` is a shunt susceptance in MVAr at V = 1.0 pu.
Branch ``ratio`` is the off-nominal tap at the *from* end (0 means 1.0).
"""

from __future__ import annotations

from dataclasses import dataclass

BASE_MVA = 100.0
N_BUS = 14

#: bus_i, type, Pd (MW), Qd (MVar), Gs (MW), Bs (MVar), Vm (pu), Va (deg)
BUS_RAW = [
    (1, 3, 0.0, 0.0, 0.0, 0.0, 1.06, 0.0),
    (2, 2, 21.7, 12.7, 0.0, 0.0, 1.045, -4.98),
    (3, 2, 94.2, 19.0, 0.0, 0.0, 1.01, -12.72),
    (4, 1, 47.8, -3.9, 0.0, 0.0, 1.019, -10.33),
    (5, 1, 7.6, 1.6, 0.0, 0.0, 1.02, -8.78),
    (6, 2, 11.2, 7.5, 0.0, 0.0, 1.07, -14.22),
    (7, 1, 0.0, 0.0, 0.0, 0.0, 1.062, -13.37),
    (8, 2, 0.0, 0.0, 0.0, 0.0, 1.09, -13.36),
    (9, 1, 29.5, 16.6, 0.0, 19.0, 1.056, -14.94),
    (10, 1, 9.0, 5.8, 0.0, 0.0, 1.051, -15.10),
    (11, 1, 3.5, 1.8, 0.0, 0.0, 1.057, -14.79),
    (12, 1, 6.1, 1.6, 0.0, 0.0, 1.055, -15.07),
    (13, 1, 13.5, 5.8, 0.0, 0.0, 1.05, -15.16),
    (14, 1, 14.9, 5.0, 0.0, 0.0, 1.036, -16.04),
]

#: fbus, tbus, r (pu), x (pu), b (pu), ratio, angle (deg)
BRANCH_RAW = [
    (1, 2, 0.01938, 0.05917, 0.0528, 0.0, 0.0),
    (1, 5, 0.05403, 0.22304, 0.0492, 0.0, 0.0),
    (2, 3, 0.04699, 0.19797, 0.0438, 0.0, 0.0),
    (2, 4, 0.05811, 0.17632, 0.0340, 0.0, 0.0),
    (2, 5, 0.05695, 0.17388, 0.0346, 0.0, 0.0),
    (3, 4, 0.06701, 0.17103, 0.0128, 0.0, 0.0),
    (4, 5, 0.01335, 0.04211, 0.0, 0.0, 0.0),
    (4, 7, 0.0, 0.20912, 0.0, 0.978, 0.0),
    (4, 9, 0.0, 0.55618, 0.0, 0.969, 0.0),
    (5, 6, 0.0, 0.25202, 0.0, 0.932, 0.0),
    (6, 11, 0.09498, 0.19890, 0.0, 0.0, 0.0),
    (6, 12, 0.12291, 0.25581, 0.0, 0.0, 0.0),
    (6, 13, 0.06615, 0.13027, 0.0, 0.0, 0.0),
    (7, 8, 0.0, 0.17615, 0.0, 0.0, 0.0),
    (7, 9, 0.0, 0.11001, 0.0, 0.0, 0.0),
    (9, 10, 0.03181, 0.08450, 0.0, 0.0, 0.0),
    (9, 14, 0.12711, 0.27038, 0.0, 0.0, 0.0),
    (10, 11, 0.08205, 0.19207, 0.0, 0.0, 0.0),
    (12, 13, 0.22092, 0.19988, 0.0, 0.0, 0.0),
    (13, 14, 0.17093, 0.34802, 0.0, 0.0, 0.0),
]

#: bus, Pg (MW), Qg (MVar), Qmax, Qmin, Vg (pu), Pmax (MW), Pmin
GEN_RAW = [
    (1, 232.4, -16.9, 10.0, 0.0, 1.06, 332.4, 0.0),
    (2, 40.0, 42.4, 50.0, -40.0, 1.045, 140.0, 0.0),
    (3, 0.0, 23.4, 40.0, 0.0, 1.01, 100.0, 0.0),
    (6, 0.0, 12.2, 24.0, -6.0, 1.07, 100.0, 0.0),
    (8, 0.0, 17.4, 24.0, -6.0, 1.09, 100.0, 0.0),
]

#: Published IEEE 14-bus solution (MATPOWER bus Vm / Va columns), used as the
#: independent reference for the power-flow test.
PUBLISHED_VM = [b[6] for b in BUS_RAW]
PUBLISHED_VA_DEG = [b[7] for b in BUS_RAW]


@dataclass(frozen=True)
class Bus:
    bus: int
    type: int
    pd: float  # MW
    qd: float  # MVar
    gs: float  # MW
    bs: float  # MVar
    vm: float  # pu (setpoint for slack / PV)
    va_deg: float


@dataclass(frozen=True)
class Branch:
    index: int
    fbus: int
    tbus: int
    r: float
    x: float
    b: float
    ratio: float
    shift_deg: float


@dataclass(frozen=True)
class Gen:
    bus: int
    pg: float
    qg: float
    qmax: float
    qmin: float
    vg: float
    pmax: float
    pmin: float


def buses() -> list[Bus]:
    return [Bus(*row) for row in BUS_RAW]


def branches() -> list[Branch]:
    out = []
    for i, (f, t, r, x, b, ratio, shift) in enumerate(BRANCH_RAW):
        out.append(Branch(i, f, t, r, x, b, ratio if ratio else 1.0, shift))
    return out


def gens() -> list[Gen]:
    return [Gen(*row) for row in GEN_RAW]


def slack_bus() -> int:
    return next(b.bus for b in buses() if b.type == 3)


def pv_buses() -> list[int]:
    return [b.bus for b in buses() if b.type == 2]


def pq_buses() -> list[int]:
    return [b.bus for b in buses() if b.type == 1]


def load_pq() -> tuple[list[float], list[float]]:
    """Net scheduled load (P, Q) in pu at every bus, shunts excluded."""
    p = [b.pd / BASE_MVA for b in buses()]
    q = [b.qd / BASE_MVA for b in buses()]
    return p, q


def shunt_pu() -> list[complex]:
    """Shunt admittance to ground at every bus, in pu."""
    return [complex(b.gs, b.bs) / BASE_MVA for b in buses()]
