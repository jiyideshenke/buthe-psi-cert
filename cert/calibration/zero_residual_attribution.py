"""Attribute the residual |Z(gamma_n)| of the 200-zero calibration.

The calibration reports |Z_alg(gamma_ref)| ~ 3e-13 at the refined zeros while
our Euler-Maclaurin computation agrees with mpmath's zeta to ~1e-31.  If the
residual came from the kernel it would show up in that comparison; it does
not.  Here we compute |Z'(gamma_n)| with the analytic derivative
(Theta' is exact, zeta' comes from mpmath's own differentiated zeta) and
infer the accuracy of the reference zero from

    |gamma_ref - gamma_exact| = |Z(gamma_ref)| / |Z'(gamma_ref)|.

Usage: python3 zero_residual_attribution.py --out zero_residual_attribution.json
"""

import argparse
import json
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import mp_em

HERE = os.path.dirname(os.path.abspath(__file__))


def Z_and_dZ(t, dps=40):
    """Z(t) and Z'(t) with the Euler-Maclaurin reference (analytic derivative)."""
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1) / 2, tt)
    z = mp_em.zeta_em_mp(s, dps=dps)
    zp = mp.zeta(s, derivative=1)
    th = mp_em.theta_mp(tt, dps)
    thp = mp.mpf(1) / 2 * mp.log(tt / (2 * mp.pi)) + 1 / (24 * tt)
    ez = mp.e ** (mp.j * th) * z
    val = mp.re(ez)
    der = mp.re(mp.e ** (mp.j * th) * mp.j * (thp * z + zp))
    return val, der


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib", default=os.path.join(HERE, "..", "calibrate_200.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "zero_residual_attribution.json"))
    args = ap.parse_args()
    j = json.load(open(args.calib, encoding="utf-8"))
    rows = j["rows"]
    pick = [rows[0], rows[99], rows[-1]]
    out = []
    for r in pick:
        g = mp.mpf(r["gamma_ref"])
        val, der = Z_and_dZ(g)
        implied = abs(val) / abs(der) if der != 0 else mp.inf
        out.append({"n": r["n"], "gamma_ref": r["gamma_ref"],
                    "absZ": float(abs(val)), "absZprime": float(abs(der)),
                    "implied_zero_error": float(implied),
                    "float64_resolution_of_gamma": float(abs(mp.mpf(r["gamma_loc_float"]) - g)),
                    "absZ_alg_from_calibration": r["absZ_alg_40dps"],
                    "Z_alg_minus_mpmath_zeta": r["Z_alg_minus_gen"]})
        print("n=%3d |Z|=%.4e |Z'|=%.4e  implied |gamma_ref-gamma_exact|=%.4e "
              "| float64 rounding=%.4e | Z_alg-zeta_mp=%.3e"
              % (r["n"], abs(val), abs(der), implied,
                 out[-1]["float64_resolution_of_gamma"],
                 r["Z_alg_minus_gen"]), flush=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump({"rows": out}, fh, indent=2)
    print("written", args.out)


if __name__ == "__main__":
    main()
