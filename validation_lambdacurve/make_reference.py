"""Reference values from lambdacurve for tests/test_lambda_rules.m.

lambdacurve is the Python package of the OneOverF separation work
(github.com/amisepa/oneoverf-separation, folder lambdacurve/). ASCENT ports
two of its parts to MATLAB, and this script records what the package gives
on the same inputs:

1. band_power: censored power-law background (Whittle deviance), total,
   aperiodic and periodic alpha power, on the 64 sample-data spectra written by
   export_sample_spectra.m, for the 6-16 Hz and 6-25 Hz censor windows.
2. lambda_curve and placement: on simulated ln a and ln b (stored with
   "sim" in their names; they stand for no measurement), within and between
   subjects, with the bootstrap draws exported so that MATLAB can reuse them.

    python validation_lambdacurve/make_reference.py --lambdacurve <path to lambdacurve/src>

Writes tests/lambdacurve_reference.mat. Needs numpy and scipy.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NBOOT = 300      # kept small: the draws are stored in the reference file
BAND = (8.0, 13.0)
FIT = (2.0, 45.0)
CENSORS = {"c616": ((6.0, 16.0),), "c625": ((6.0, 25.0),)}


def draws(n, nboot=NBOOT, seed=0):
    """The draws lambda_curve takes from default_rng(seed), in its order (1-based idx)."""
    rng = np.random.default_rng(seed)
    idx, w = np.empty((n, nboot)), np.empty((n, nboot))
    for k in range(nboot):
        idx[:, k] = rng.integers(0, n, n) + 1
        w[:, k] = rng.dirichlet(np.ones(n))
    return idx, w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lambdacurve", help="folder that contains the lambdacurve package (its src/)")
    a = ap.parse_args()
    if a.lambdacurve:
        sys.path.insert(0, a.lambdacurve)
    import lambdacurve as L

    out = {}
    S = loadmat(HERE / "sample_spectra.mat", squeeze_me=True)
    P, f = np.atleast_2d(S["psd"]).astype(float), np.asarray(S["freqs"], float).ravel()
    out["psd"], out["freqs"] = P, f
    out["band"], out["fit_range"] = np.array(BAND), np.array(FIT)
    for name, censor in CENSORS.items():
        res = [L.band_power(p, f, BAND, FIT, censor) for p in P]
        for key in ("tot", "b", "a", "exponent", "offset", "dev"):
            out[f"{name}_{key}"] = np.array([r[key] for r in res])
        out[f"{name}_censor"] = np.array(censor)

    rng = np.random.default_rng(12)
    n = 80
    x = rng.uniform(6, 18, n)
    cov = np.column_stack([rng.integers(0, 2, n), rng.normal(size=n)]).astype(float)
    cases = {
        # between subjects, background falls with x faster than periodic power
        "between": (0.5 - 0.05 * x + rng.normal(0, 0.5, n),
                    1 - 0.10 * x + rng.normal(0, 0.4, n), x, cov),
        # within: periodic and background rise, background more: crossover inside [0 1]
        "within_inside": (rng.normal(0.5, 0.4, 30), rng.normal(0.9, 0.3, 30), None, None),
        # within: periodic rises, background flat: crossover far outside
        "within_outside": (rng.normal(0.6, 0.4, 30), rng.normal(0.0, 0.3, 30), None, None),
    }
    for name, (la, lb, xx, cc) in cases.items():
        r = L.lambda_curve(la, lb, x=xx, covariates=cc, nboot=NBOOT)
        idx, w = draws(r.n)
        d = r.to_dict()
        out[f"{name}_sim_la"], out[f"{name}_sim_lb"] = la, lb
        out[f"{name}_x"] = np.zeros((0, 0)) if xx is None else xx
        out[f"{name}_cov"] = np.zeros((0, 0)) if cc is None else cc
        out[f"{name}_idx"], out[f"{name}_w"] = idx.astype(np.uint8), w
        for key in ("s_a", "s_b", "lam_star", "p_cross_in_01"):
            out[f"{name}_{key}"] = float(getattr(r, key))
        out[f"{name}_ci"], out[f"{name}_hdi"] = np.array(r.ci), np.array(r.hdi)
        out[f"{name}_s_a_ci"], out[f"{name}_s_b_ci"] = np.array(r.s_a_ci), np.array(r.s_b_ci)
        out[f"{name}_lam0"], out[f"{name}_lam1"] = np.array(r.lam0), np.array(r.lam1)
        out[f"{name}_lam0_ci90"], out[f"{name}_lam1_ci90"] = np.array(r.lam0_ci90), np.array(r.lam1_ci90)
        out[f"{name}_curve"] = r.curve
        out[f"{name}_placement"] = d["placement"]
        out[f"{name}_verdict"] = d["verdict"]
        print(f"{name}: lambda* {r.lam_star:.3f}, placement {d['placement']}, verdict {d['verdict']}")

    out["note"] = ("lambdacurve reference for ASCENT: sample-data spectra (band_power) and "
                   "simulated ln a, ln b (lambda_curve). Simulated values are named *_sim_*.")
    savemat(ROOT / "tests" / "lambdacurve_reference.mat", out, do_compression=True)
    print("wrote tests/lambdacurve_reference.mat")


if __name__ == "__main__":
    main()
