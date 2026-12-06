"""Reduction link 1: merge zero shards, verify index coverage, emit merged array."""
import glob, json, os, re, sys
import numpy as np


def main():
    d = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(d, "merged.npz")
    files = sorted(glob.glob(os.path.join(d, "part-*.npz")))
    shards = []
    for f in files:
        m = re.search(r"part-(\d+)-(\d+)\.npz$", os.path.basename(f))
        if not m:
            continue
        lo, hi = int(m.group(1)), int(m.group(2))
        z = np.load(f)
        shards.append({"file": f, "lo": lo, "hi": hi,
                        "n": int(z["gamma"].size),
                        "max_step": float(np.max(z["step"])) if z["step"].size else 0.0})
    shards.sort(key=lambda s: s["lo"])
    rep = {"shards": len(shards), "files": [os.path.basename(s["file"]) for s in shards]}
    if not shards:
        print(json.dumps(rep, indent=1))
        return
    gaps = []
    for a, b in zip(shards, shards[1:]):
        if a["hi"] != b["lo"]:
            gaps.append([a["hi"], b["lo"]])
    rep["contiguous"] = (not gaps) and shards[0]["lo"] in (0, 1)
    rep["gaps"] = gaps
    rep["covered_zeros"] = sum(s["hi"] - s["lo"] + 1 for s in shards)
    rep["count_mismatch"] = [s["file"] for s in shards if s["n"] != s["hi"] - s["lo"] + 1]
    rep["max_newton_step"] = max(s["max_step"] for s in shards)
    gam = []
    for s in shards:
        gam.append(np.load(s["file"])["gamma"])
    if gam:
        allg = np.concatenate(gam)
        rep["merged_count"] = int(allg.size)
        rep["strictly_increasing"] = bool(np.all(np.diff(allg) > 0))
        rep["first_gamma"] = float(allg[0])
        rep["last_gamma"] = float(allg[-1])
        np.savez(out, gamma=allg)
        rep["merged_out"] = out
    rep["next_link"] = "merged gamma -> Buchenwald per-block sum -> (mLo, mHi)"
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()