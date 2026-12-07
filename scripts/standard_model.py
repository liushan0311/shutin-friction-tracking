"""Standard friction model on MIP-5H: pipe friction (Haaland friction factor, drag reduction DR) to the top cluster
plus Crump-Conway perforation friction, scored on the same end-of-stage shut-in targets as the transfer.
Casing ID 4.778 in (5-1/2 in) is assumed; shots per stage and hole size are from the Final Frac Summary."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import sitrack as st


def pipe_MPa(q, L, D_m, DR, rough=0.045e-3, rho=1000.0, mu=1e-3):
    v = q / 60 / (np.pi / 4 * D_m ** 2); Re = rho * v * D_m / mu
    f = (1 / (-1.8 * np.log10((rough / D_m / 3.7) ** 1.11 + 6.9 / Re))) ** 2
    return (1 - DR) * f * L / D_m * rho * v ** 2 / 2 / 1e6


def perf_MPa(q, N, d_in, Cd, ppg=8.34):
    return 0.2369 * (q / 0.158987) ** 2 * ppg / (N ** 2 * d_in ** 4 * Cd ** 2) * 0.00689476


D = st.friction_table().merge(st.depths()[["stage", "md_top"]].rename(columns={"stage": "k"}), on="k", how="left")
X = D.dropna(subset=["kp"]).copy()
ID = 4.778 * 0.0254
print(f"transfers scored: {len(X)}; previous-stage transfer MAE {np.mean(np.abs(X.pr - X.dP)):.2f} MPa")
print("standard model MAE / bias, MPa (40 shots of 0.42 in):")
for DR in (0.6, 0.7, 0.8):
    for Cd in (0.6, 0.85):
        pr = pipe_MPa(X.q_pre, X.md_top, ID, DR) + perf_MPa(X.q_pre, 40, 0.42, Cd)
        print(f"  DR {DR:.1f}, Cd {Cd:.2f}: {np.mean(np.abs(pr - X.dP)):6.2f} / {np.mean(pr - X.dP):+6.2f}")
print(f"measured friction drop median {X.dP.median():.1f} MPa; pipe only (DR 0.7) median "
      f"{pipe_MPa(X.q_pre, X.md_top, ID, 0.7).median():.1f}; perforations (Cd 0.85) median {perf_MPa(X.q_pre, 40, 0.42, 0.85).median():.1f}")
