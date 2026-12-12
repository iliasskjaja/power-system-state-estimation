"""State estimation: measurement model, observability and WLS recovery."""

import numpy as np
import pytest

from se import measurements as M, network, wls

SEED = 20261212


@pytest.fixture(scope="module")
def ref():
    return network.reference_operating_point()


@pytest.fixture(scope="module")
def net():
    return M.Network()


@pytest.fixture(scope="module")
def sets(ref, net):
    return M.true_measurements(ref.vm, ref.va, net)


def test_measurement_counts(sets):
    assert len(sets["standard"]) == 53
    assert len(sets["partial"]) == 33
    assert sets["standard"].count("V") == 9
    assert sets["standard"].count("Pf") == 12


def test_measurements_reproduce_their_own_prediction(ref, net, sets):
    x = net.pack(ref.vm, ref.va)
    for ms in sets.values():
        assert np.max(np.abs(net.predict(x, ms) - ms.z)) < 1e-12


def test_analytic_jacobian_matches_finite_differences(ref, net, sets):
    x_true = net.pack(ref.vm, ref.va)
    rng = np.random.default_rng(11)
    states = [x_true, x_true + np.concatenate([rng.normal(0, 0.02, 13), rng.normal(0, 0.02, 14)])]
    for x in states:
        for ms in sets.values():
            assert np.max(np.abs(net.jacobian(x, ms) - net.numerical_jacobian(x, ms))) < 1e-6


def test_standard_set_is_observable(net, sets):
    obs = wls.check_observability(net, sets["standard"])
    assert obs.observable
    assert obs.rank == 27
    assert obs.redundancy == 53 - 27
    assert obs.condition_number < 1e3


def test_partial_set_is_not_observable(net, sets):
    obs = wls.check_observability(net, sets["partial"])
    assert not obs.observable
    assert obs.rank == 17
    assert obs.unobservable_buses == [10, 11, 12, 13, 14]


def test_unobservable_set_fails_loudly(net, sets):
    with pytest.raises(wls.NotObservableError) as excinfo:
        wls.estimate(sets["partial"], net=net)
    message = str(excinfo.value)
    assert "not observable" in message
    assert "rank(Jacobian) = 17" in message
    assert "10, 11, 12, 13, 14" in message
    assert excinfo.value.rank == 17


def test_noise_free_recovery_is_exact(ref, net, sets):
    res = wls.estimate(sets["standard"], net=net)
    assert res.converged
    assert res.iterations <= 10
    assert np.max(np.abs(res.vm - ref.vm)) < 1e-8
    assert np.max(np.abs(np.rad2deg(res.va - ref.va))) < 1e-6
    assert res.objective < 1e-12


def test_noisy_estimate_stays_close(ref, net):
    ms = M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=1.0, net=net)
    res = wls.estimate(ms, net=net)
    cmp = wls.compare_with_reference(res, ref.vm, ref.va)
    assert res.converged
    assert cmp["max_dv_pu"] < 0.01
    assert cmp["max_dtheta_deg"] < 0.6
    # J follows a chi-square law with m - n = 26 degrees of freedom
    assert 0.2 * 26 < res.objective < 2.5 * 26


def test_seed_reproducibility(ref, net):
    a = M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=1.0, net=net)
    b = M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=1.0, net=net)
    c = M.synthetic_measurements(ref.vm, ref.va, seed=SEED + 1, noise=1.0, net=net)
    assert np.array_equal(a.z, b.z)
    assert not np.array_equal(a.z, c.z)


def test_flat_start_is_not_the_answer(ref, net):
    x_flat = wls.flat_start()
    assert np.max(np.abs(x_flat - net.pack(ref.vm, ref.va))) > 0.1


def test_error_grows_with_noise(ref, net):
    errors = []
    for level in (0.5, 2.0):
        ms = M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=level, net=net)
        res = wls.estimate(ms, net=net)
        errors.append(wls.compare_with_reference(res, ref.vm, ref.va)["max_dv_pu"])
    assert errors[0] < errors[1]
