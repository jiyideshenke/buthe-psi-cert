"""Merge the zero lists produced by the two branches into one list.

  * cert/gram_em_1e4_zeros.npy   : 14 <= t <= 1e4,  Euler-Maclaurin branch
                                    (cert/gram_em_scan.py)
  * cert/gb_6e4_rs_zeros.npy     : 1e4 <= t <= 6e4, Riemann-Siegel branch
                                    (cert/gpu_gram_block.py, --t-min 1e4)

The explicit formula of Buethe sums over *all* zeros, so both parts are
needed; the Logan kernel does not vanish for small ordinates.

The merged list is also compared against the independently verified shard
cert/part-1-200.npz (residuals <= 6.66e-22 against mp.zetazero).

Usage: python3 build_zero_list.py --out zeros_combined.npy
"""

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--em", default="gram_em_1e4_zeros.npy")
    ap.add_argument("--rs", default="gb_6e4_rs_zeros.npy")
    ap.add_argument("--shard", default="part-1-200.npz")
    ap.add_argument("--out", default="zeros_combined.npy")
    ap.add_argument("--json-out", default="zeros_combined.json")
    args = ap.parse_args()

    em = np.load(os.path.join(HERE, args.em)).ravel()
    rs = np.load(os.path.join(HERE, args.rs)).ravel()
    em = np.asarray(em, dtype=np.float64)
    rs = np.asarray(rs, dtype=np.float64)
    allz = np.sort(np.concatenate([em, rs]))
    # drop duplicates (the two branches meet at t = 1e4)
    keep = np.concatenate([[True], np.diff(allz) > 1e-9])
    allz = allz[keep]

    info = {"em_count": int(len(em)), "rs_count": int(len(rs)),
            "merged_count": int(len(allz)),
            "t_min": float(allz[0]) if len(allz) else None,
            "t_max": float(allz[-1]) if len(allz) else None}

    shard = os.path.join(HERE, args.shard)
    if os.path.exists(shard):
        d = np.load(shard)
        gam = np.asarray(d["gamma"], dtype=np.float64)
        diffs = []
        for g in gam:
            j = int(np.searchsorted(allz, g))
            best = None
            for k in (j - 1, j, j + 1):
                if 0 <= k < len(allz):
                    dd = abs(allz[k] - g)
                    if best is None or dd < best:
                        best = dd
            diffs.append(best if best is not None else float("nan"))
        diffs = np.array(diffs)
        info["shard_compared"] = int(len(gam))
        info["shard_max_abs_diff"] = float(np.nanmax(diffs))
        info["shard_median_abs_diff"] = float(np.nanmedian(diffs))
        info["shard_matched_within_1e-6"] = int(np.sum(diffs < 1e-6))

    np.save(os.path.join(HERE, args.out), allz)
    with open(os.path.join(HERE, args.json_out), "w", encoding="utf-8") as fh:
        json.dump(info, fh, indent=2)
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
