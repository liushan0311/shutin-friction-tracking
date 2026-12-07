"""How was the service company's real-time BH_PRESS channel in the public MIP-5H CSV files computed?
Regress (BH_PRESS - TR_PRESS) on a constant, the slurry hydrostatic gradient and q**1.75.
Only stages 1 and 10-13 of the CSV package are readable; the other files are damaged in the source archive.

usage: python scripts/vendor_bhp.py <folder with the extracted Pump_data_for_MIP_5H_CSVandRDV_formats.zip>"""
import glob, os, sys
import numpy as np
import pandas as pd

S = sys.argv[1]
PPA, PSI, BPM = 119.826, 0.00689476, 0.158987
rows = []
for k in (1, 10, 11, 12, 13):
    f = glob.glob(os.path.join(S, "**", f"*_Stg{k}.csv"), recursive=True)
    if not f:
        print(f"stage {k}: file not found"); continue
    d = pd.read_csv(f[0], skiprows=[1], low_memory=False, encoding="latin1", on_bad_lines="skip")
    for c in d.columns[1:]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["off"] = (d.BH_PRESS - d.TR_PRESS) * PSI; d["q"] = d.SLUR_RATE * BPM; d["cb"] = d.BH_PROP_CON * PPA
    x = d[(d.q > 3) & d.off.between(0, 60)].copy()
    rho = 1000 + x.cb * (1 - 1000 / 2650)
    A = np.c_[np.ones(len(x)), rho * 9.81 / 1e6, x.q ** 1.75]
    b = np.linalg.lstsq(A, x.off, rcond=None)[0]; res = x.off - A @ b
    rows.append(dict(stage=k, n=len(x), offset_median_MPa=x.off.median(), fit_depth_m=b[1], fit_const_MPa=b[0],
                     fit_friction_coef=-b[2], resid_sd_MPa=res.std(), NET_minus_BH_psi=(d.NET_PRESS - d.BH_PRESS).median()))
print(pd.DataFrame(rows).round(3).to_string(index=False))
print("fresh-water hydrostatic at 2301 m TVD = %.2f MPa" % (1000 * 9.81 * 2301 / 1e6))
