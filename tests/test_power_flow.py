"""Reference power flow: the operating point every experiment starts from."""

import numpy as np
import pytest

from se import case14, network


@pytest.fixture(scope="module")
def ref():
    return network.reference_operating_point()


def test_case_shape():
    assert len(case14.buses()) == 14
    assert len(case14.branches()) == 20
    assert len(case14.gens()) == 5
    assert sum(1 for b in case14.buses() if b.type == 3) == 1
    assert [b.bus for b in case14.buses() if b.type == 2] == [2, 3, 6, 8]


def test_ybus_is_symmetric_without_phase_shifters():
    y = network.build_ybus()
    assert y.shape == (14, 14)
    assert np.allclose(y, y.T)


def test_power_flow_converges(ref):
    assert ref.converged
    assert ref.iterations <= 10
    assert ref.mismatch < 1e-9


def test_matches_published_ieee14_solution(ref):
    vm_pub = np.array(case14.PUBLISHED_VM)
    va_pub = np.array(case14.PUBLISHED_VA_DEG)
    assert np.max(np.abs(ref.vm - vm_pub)) < 2e-3
    assert np.max(np.abs(np.rad2deg(ref.va) - va_pub)) < 0.03


def test_active_losses(ref):
    losses = ref.p_inj.sum() * case14.BASE_MVA
    assert 13.0 < losses < 13.8


def test_matches_pandapower(ref):
    """Independent cross-check of the same case, when pandapower is installed."""
    pp = pytest.importorskip("pandapower")
    net = pp.networks.case14()
    pp.runpp(net, init="flat")
    assert np.max(np.abs(ref.vm - net.res_bus.vm_pu.values)) < 1e-8
    assert np.max(np.abs(np.rad2deg(ref.va) - net.res_bus.va_degree.values)) < 1e-6
    losses = ref.p_inj.sum() * case14.BASE_MVA
    pp_losses = net.res_line.pl_mw.sum() + net.res_trafo.pl_mw.sum()
    assert abs(losses - pp_losses) < 1e-6
