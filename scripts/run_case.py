#!/usr/bin/env python3
"""Run the whole IEEE 14 bus state-estimation case and write results/ + figures/.

Usage:  python scripts/run_case.py
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from se import case14, measurements as M, network, plots, wls  # noqa: E402

SEED = 20261212
MC_RUNS = 50
NOISE_LEVELS = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0]


def main() -> None:
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "figures").mkdir(exist_ok=True)
    net = M.Network()
    ref = network.reference_operating_point()
    sets = M.true_measurements(ref.vm, ref.va, net)
    out: dict = {}

    # -- reference power flow -------------------------------------------------
    out["reference"] = {
        "source": "MATPOWER case14 (IEEE 14 bus), 100 MVA base",
        "converged": bool(ref.converged),
        "iterations": int(ref.iterations),
        "max_mismatch_pu": float(ref.mismatch),
        "active_losses_mw": float(ref.p_inj.sum() * case14.BASE_MVA),
        "vm_pu": [round(float(v), 6) for v in ref.vm],
        "va_deg": [round(float(np.rad2deg(a)), 4) for a in ref.va],
        "max_dv_vs_published_pu": float(np.max(np.abs(ref.vm - np.array(case14.PUBLISHED_VM)))),
        "max_dtheta_vs_published_deg": float(np.max(np.abs(np.rad2deg(ref.va) - np.array(case14.PUBLISHED_VA_DEG)))),
    }

    # -- observability of both measurement sets -------------------------------
    obs = {}
    for name, ms in sets.items():
        o = wls.check_observability(net, ms)
        obs[name] = {
            "measurements": len(ms),
            "by_kind": ms.summary()["by_kind"],
            "states": o.n_states,
            "rank": o.rank,
            "redundancy": o.redundancy,
            "observable": o.observable,
            "unobservable_buses": o.unobservable_buses,
            "gain_condition_number": round(o.condition_number, 1),
        }
    out["observability"] = obs

    # -- unobservable set must fail loudly ------------------------------------
    try:
        wls.estimate(sets["partial"], net=net)
        out["unobservable_behaviour"] = {"raised": False}
    except wls.NotObservableError as exc:
        out["unobservable_behaviour"] = {
            "raised": True,
            "type": "NotObservableError",
            "message": str(exc),
            "rank": exc.rank,
            "unobservable_buses": exc.unobservable_buses,
        }

    # -- exact recovery with noise-free telemetry ------------------------------
    exact = wls.estimate(M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=0.0), net=net)
    out["noise_free"] = {
        "iterations": exact.iterations,
        "converged": bool(exact.converged),
        "objective": exact.objective,
        "max_abs_residual_pu": exact.max_abs_residual,
        **wls.compare_with_reference(exact, ref.vm, ref.va),
    }

    # -- nominal noise, fixed seed -------------------------------------------
    nominal = M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=1.0)
    est = wls.estimate(nominal, net=net)
    out["nominal_noise"] = {
        "seed": SEED,
        "measurements": len(nominal),
        "iterations": est.iterations,
        "converged": bool(est.converged),
        "objective": round(est.objective, 3),
        "degrees_of_freedom": len(nominal) - wls.N_STATE,
        "max_normalized_residual": round(est.max_residual_sigma, 2),
        **{k: round(v, 6) for k, v in wls.compare_with_reference(est, ref.vm, ref.va).items()},
        "vm_pu": [round(float(v), 6) for v in est.vm],
        "va_deg": [round(float(np.rad2deg(a)), 4) for a in est.va],
    }

    # -- Monte Carlo: how the error grows with the noise ---------------------
    sweep = []
    for level in NOISE_LEVELS:
        d_v, d_th, js = [], [], []
        for k in range(MC_RUNS):
            ms = M.synthetic_measurements(ref.vm, ref.va, seed=SEED + k, noise=level)
            r = wls.estimate(ms, net=net)
            cmp = wls.compare_with_reference(r, ref.vm, ref.va)
            d_v.append(cmp["max_dv_pu"])
            d_th.append(cmp["max_dtheta_deg"])
            js.append(r.objective)
        sweep.append({
            "noise_scale": level,
            "runs": MC_RUNS,
            "max_dv_pu": float(np.max(d_v)),
            "mean_max_dv_pu": float(np.mean(d_v)),
            "rms_dv_pu": float(np.sqrt(np.mean(np.square(d_v)))),
            "max_dtheta_deg": float(np.max(d_th)),
            "rms_dtheta_deg": float(np.sqrt(np.mean(np.square(d_th)))),
            "mean_objective": float(np.mean(js)),
        })
    out["monte_carlo"] = {"seed0": SEED, "runs_per_level": MC_RUNS, "levels": sweep}

    # -- pandapower cross-check of the power flow (if available) -------------
    try:
        import pandapower as pp

        pp_net = pp.networks.case14()
        pp.runpp(pp_net, init="flat")
        out["pandapower_check"] = {
            "max_dv_pu": float(np.max(np.abs(ref.vm - pp_net.res_bus.vm_pu.values))),
            "max_dtheta_deg": float(np.max(np.abs(np.rad2deg(ref.va) - pp_net.res_bus.va_degree.values))),
            "active_losses_mw": float(pp_net.res_line.pl_mw.sum() + pp_net.res_trafo.pl_mw.sum()),
        }
    except Exception as exc:  # pragma: no cover - optional dependency
        out["pandapower_check"] = {"available": False, "error": str(exc)}

    (ROOT / "results" / "summary.json").write_text(json.dumps(out, indent=2) + "\n")

    # -- figures -------------------------------------------------------------
    plots.figure_network(sets["standard"], str(ROOT / "figures" / "network.png"))
    plots.figure_estimate(ref.vm, ref.va, est.vm, est.va, str(ROOT / "figures" / "estimate.png"),
                          "bruit nominal, sigma = 0.4 % en tension")
    plots.figure_error_vs_noise(
        [s["noise_scale"] for s in sweep],
        [s["rms_dv_pu"] for s in sweep],
        [s["max_dv_pu"] for s in sweep],
        [s["rms_dtheta_deg"] for s in sweep],
        [s["max_dtheta_deg"] for s in sweep],
        str(ROOT / "figures" / "error_vs_noise.png"),
    )
    plots.figure_residuals(est.normalized_residuals, str(ROOT / "figures" / "residuals.png"))
    histories = {}
    for level in (0.0, 0.5, 1.0, 2.0):
        ms = M.synthetic_measurements(ref.vm, ref.va, seed=SEED, noise=level)
        histories[f"bruit x{level:g}"] = wls.estimate(ms, net=net).history
    plots.figure_convergence(histories, str(ROOT / "figures" / "convergence.png"))

    print(json.dumps({k: out[k] for k in ("reference", "observability", "noise_free", "nominal_noise")}, indent=2))
    print("\nMonte Carlo:")
    for s in sweep:
        print(f"  bruit x{s['noise_scale']:<5g} max|dV| = {s['max_dv_pu']*1e3:6.2f} m pu   "
              f"RMS|dtheta| = {s['rms_dtheta_deg']:.3f} deg   J moyen = {s['mean_objective']:.1f}")
    print("\npandapower:", out["pandapower_check"])


if __name__ == "__main__":
    main()
