"""Stage-to-stage friction transfer on MIP-5H, scored on the measured end-of-stage shut-in friction drop,
against simple baselines that use the same targets: first-stage coefficient, median of the three previous
coefficients, and no friction (the service company's real-time bottomhole channel removes none)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import sitrack as st

D = st.friction_table()
D["k_first"] = D.kf.iloc[0]
D["k_med3"] = D.kf.shift(1).rolling(3, min_periods=1).median()
X = D.dropna(subset=["kp"]).copy()
X["previous stage"] = X.pr
X["median of previous three"] = X.k_med3 * X.q_pre ** st.EXPONENT
X["first stage"] = X.k_first * X.q_pre ** st.EXPONENT
X["no friction"] = 0.0
e = X.pr - X.dP
print(f"stages with a shut-in: {len(D)}; transfers scored: {len(X)}")
print(f"previous-stage transfer: MAE {e.abs().mean():.2f} MPa, bias {e.mean():+.2f} MPa (median {e.median():+.2f}), "
      f"median relative error {(e.abs() / X.dP).median():.1%}")
print(f"measured friction drop: median {X.dP.median():.1f} MPa; coefficient median {D.kf.median():.3f} MPa/(m3/min)^1.75")
print("\nMAE by predictor, MPa:")
for c in ("previous stage", "median of previous three", "first stage", "no friction"):
    print(f"  {c:26s} {np.mean(np.abs(X[c] - X.dP)):6.2f}")
# flag rule (uses only recorded shut-ins): reference = median of the coefficients before the latest one (up to three);
# flag the next stage if the latest coefficient departs from the reference by more than 25 %
D["ref"] = D.kf.shift(2).rolling(3, min_periods=2).median()
Y = D.dropna(subset=["kp", "ref"]).copy()
Y["flag"] = (Y.kp - Y.ref).abs() / Y.ref > 0.25
ae = (Y.pr - Y.dP).abs()
print(f"\nflag rule: {Y.flag.sum()} of {len(Y)} stages flagged; median |error| flagged {ae[Y.flag].median():.2f} "
      f"vs not flagged {ae[~Y.flag].median():.2f} MPa")
os.makedirs(os.path.join(st.ROOT, "results"), exist_ok=True)
X.to_csv(os.path.join(st.ROOT, "results", "friction_transfer.csv"), index=False)
