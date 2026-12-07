"""Propagate friction uncertainty into the D4 result on MIP-5H.
(a) transfer error: each stage's coefficient is multiplied by exp(e), e drawn from the observed ln(k_i / k_(i-1));
(b) slurry versus clean-fluid friction: k(t) = k_prev * (1 + g * phi(t)), phi = proppant volume fraction of the
    wellbore column, g = +/-2.5 (about +/-30 % at 3 lbm/gal).
Thresholds are recalibrated on the normal stages in every replicate.
Note: the paper draws e from the transfers of all three data sets; this release draws it from MIP-5H only
(set --pool to a one-column text file of log-ratios to use another pool)."""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import sitrack as st

ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=300); ap.add_argument("--seed", type=int, default=20261126)
ap.add_argument("--pool", default=None); a = ap.parse_args()
rng = np.random.default_rng(a.seed)
if a.pool:
    LR = np.loadtxt(a.pool)
else:
    F = st.friction_table().dropna(subset=["kp"]); LR = np.log(F.kf / F.kp).values
print(f"log-ratio pool: n {len(LR)}, median {np.median(LR):+.3f}, P5-P95 [{np.percentile(LR, 5):+.2f}, {np.percentile(LR, 95):+.2f}]")
phi = lambda c: (c / st.RHO_P) / (1 + c / st.RHO_P)


def run(kmul):
    r, (fa, _, _), _ = st.evaluate(st.scored(kmul, ("D4",)), "D4")
    return [v for _, v in r if v is not None], len(r), fa


L, n, fa = run(None); print(f"as published: D4 detected {len(L)}/{n}, leads {[round(float(v), 1) for v in L]}, FAR {fa:.2f}")
for g in (2.5, -2.5):
    L, n, fa = run(lambda key, CC, g=g: 1 + g * phi(CC))
    print(f"slurry {'+' if g > 0 else '-'}30%: D4 detected {len(L)}/{n}, leads {[round(float(v), 1) for v in L]}, FAR {fa:.2f}")
det, leads = [], []
for i in range(a.n):
    draws = {}

    def km(key, CC):
        if key not in draws:
            draws[key] = np.exp(rng.choice(LR))
        return np.full(len(CC), draws[key])
    L, n, _ = run(km); det.append(len(L)); leads += L
det = np.array(det); leads = np.array(leads)
print(f"Monte Carlo, {a.n} replicates: detections min {det.min()}, max {det.max()}, distribution "
      f"{ {int(v): round(float(np.mean(det == v)), 2) for v in np.unique(det)} }")
if len(leads):
    print(f"  lead median {np.median(leads):.1f} min; share of detections at least 5 min ahead {np.mean(leads >= 5):.2f}")
