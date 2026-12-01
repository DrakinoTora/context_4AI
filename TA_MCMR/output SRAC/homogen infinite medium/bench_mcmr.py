#!/usr/bin/env python3
"""MCMR side of the homogeneous benchmark (run on Linux after pip install . and setup_srac_library.py).

    python3 bench_mcmr.py [--N 20000] [--gen 150] [--skip 30] [--seed 1] [--only U235]

2-D square, all sides reflective, ONE material. Reference k is the exact matrix eigenvalue of the same
library data (referensi.json), so the only expected difference is statistical (and the small 1/N bias).
Standard error uses batch means over independent seeds: generations are correlated.
"""
import argparse, csv, json, os, time
import numpy as np
import mcmr

ap = argparse.ArgumentParser()
ap.add_argument("--N", type=int, default=20000)
ap.add_argument("--gen", type=int, default=150)
ap.add_argument("--skip", type=int, default=30)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--repeat", type=int, default=5, help="independent runs (seed, seed+1, ...)")
ap.add_argument("--only", default=None, help="run only cases whose name contains this text")
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
ref = json.load(open(os.path.join(here, "referensi.json")))
lib = mcmr.SracLibrary()
rows = []
for c in ref["cases"]:
    if a.only and a.only not in c["name"]:
        continue
    L = 1.265
    w = mcmr.World(L, L, [], [], [["m"]], [[1]], bc_top="reflective", bc_bot="reflective",
                   bc_left="reflective", bc_right="reflective")
    w.add_mixture("m", {n: N for n, b, N in c["nuclides"]}, T=c["T"],
                  bound={n: b for n, b, N in c["nuclides"] if b} or None)
    ks, t0 = [], time.time()
    for r in range(a.repeat):
        sim = w.run(N=a.N, max_save=0, mode="group", group_materials=lib, n_gen=a.gen, seed=a.seed + r, std_error=False)
        ks.append(np.mean(sim.get_tally().k_estimate[a.skip:]))
    k, se = np.mean(ks), np.std(ks, ddof=1) / np.sqrt(len(ks))
    d = (k - c["k_ref"]) * 1e5
    print(f"{c['name']:20s} T={c['T']:6.1f}  k={k:.5f} +/- {se:.5f}  ref={c['k_ref']:.5f}  {d:+7.1f} pcm  z={(k - c['k_ref']) / se:+.2f}", flush=True)
    rows.append(dict(kasus=c["name"], T_K=c["T"], k=k, se=se, k_ref=c["k_ref"], d_pcm=d, waktu_s=time.time() - t0,
                     N=a.N, gen=a.gen, skip=a.skip, repeat=a.repeat, seed=a.seed))
with open(os.path.join(here, "hasil_mcmr.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, rows[0].keys()); wr.writeheader(); wr.writerows(rows)
