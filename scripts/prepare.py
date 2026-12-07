"""Convert the public MSEEL MIP-5H files into 1-Hz SI stage records, event times and stage depths.

usage: python scripts/prepare.py <folder with the extracted EDX zip files> [output folder, default data/processed]

Needs (searched recursively under the input folder):
  MIP 5H Stage <k> ASCII.txt                   from MIP_5H_Pump_Data_ASCII_Format.zip
  NNE MIP 5H Final Frac Summary 12-14-15.xls   from MIP_5H_Treatment_Reports.zip
Event labels follow the operator's Final Frac Summary (Screen Out and Cut Short rows), checked against the Final Time Log.
"""
import glob, os, re, sys
import numpy as np
import pandas as pd

SRC = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "..", "data", "processed")
os.makedirs(os.path.join(OUT, "stages"), exist_ok=True)
PSI, BPM, PPA, LB, FT = 0.00689476, 0.158987, 119.826, 0.000453592, 0.3048
SO = {1, 4, 12, 28}                                   # screenout
CUT = {2, 3, 5, 6, 11, 13, 16, 20, 23, 24, 25}       # sand cut short on high pressure
FLAG = {1: "re-perforated mid-stage", 13: "interrupted first attempt, restarted"}


def parse_time(s):
    for fmt in ("%m:%d:%Y:%H:%M:%S", "%m/%d/%Y %H:%M:%S"):
        t = pd.to_datetime(s, format=fmt, errors="coerce")
        if t.notna().mean() > 0.9:
            return t
    return pd.to_datetime(s, errors="coerce")


files = sorted(glob.glob(os.path.join(SRC, "**", "MIP 5H Stage * ASCII.txt"), recursive=True),
               key=lambda s: int(re.findall(r"Stage (\d+)", s)[0]))
if len(files) != 30:
    sys.exit(f"expected 30 ASCII stage files under {SRC}, found {len(files)}")
rows = []
for f in files:
    k = int(re.findall(r"Stage (\d+)", f)[0])
    d = pd.read_csv(f, sep="\t", skiprows=[1, 2], low_memory=False); d.columns = [c.strip() for c in d.columns]
    t = parse_time(d["Time"])
    g = pd.DataFrame({"t_s": (t - t.dropna().iloc[0]).dt.total_seconds(),
                      "p_MPa": pd.to_numeric(d["TR PRESS"], errors="coerce") * PSI,
                      "q_m3min": pd.to_numeric(d["SLUR RATE"], errors="coerce") * BPM,
                      "c_kgm3": pd.to_numeric(d["PROP CON"], errors="coerce") * PPA,
                      "cbh_kgm3": pd.to_numeric(d["BH PROP CON"], errors="coerce") * PPA,
                      "m_prop_t": pd.to_numeric(d["TMT PROP"], errors="coerce") * LB,
                      "v_slur_m3": pd.to_numeric(d["TMT SLUR"], errors="coerce") * BPM}).dropna(subset=["t_s", "p_MPa"])
    g = g[(g.p_MPa > -1) & (g.p_MPa < 120)].reset_index(drop=True)
    p, q, c, cbh, ts = [g[x].fillna(0).values for x in ("p_MPa", "q_m3min", "c_kgm3", "cbh_kgm3", "t_s")]
    sand = np.where(c > 0.25 * PPA)[0]
    s0 = float(ts[sand[0]]) if len(sand) else np.nan
    # final sand cut: last sample >= 0.5 lbm/gal after which surface concentration stays < 0.25 lbm/gal
    tcut = np.nan
    for i in sand[::-1]:
        if c[i] >= 0.5 * PPA and i + 30 < len(c) and np.all(c[i + 10:i + 30] < 0.25 * PPA):
            tcut = float(ts[i]); break
    # rate collapse with proppant in the wellbore, after >= 25 % of the stage proppant is placed
    trate = np.nan
    if len(sand):
        qref = pd.Series(q).rolling(120, min_periods=30).median().values
        mp = g.m_prop_t.fillna(0).values; mtot = max(mp.max(), 1e-6)
        for i in range(sand[0], len(q)):
            if mp[i] >= 0.25 * mtot and qref[i] > 8 and q[i] < 0.5 * qref[i] and cbh[i] > 0.1 * PPA:
                trate = float(ts[i]); break
    seg = p[sand[0]:] if len(sand) else p
    ip = (sand[0] if len(sand) else 0) + int(np.argmax(seg)) if len(seg) else 0
    pumping = q > 3
    clamp = float(np.mean(p[pumping] > p[pumping].max() - 5)) if pumping.any() else np.nan
    lab = "screenout" if k in SO else ("cut_short" if k in CUT else "normal")
    tau = float(np.nanmin([tcut, trate])) if lab != "normal" and not (np.isnan(tcut) and np.isnan(trate)) else np.nan
    g.to_csv(os.path.join(OUT, "stages", f"mip5h_stage{k:02d}.csv.gz"), index=False, float_format="%.5g")
    rows.append(dict(stage=k, label=lab, n_s=len(g), dur_min=round(ts[-1] / 60, 1), p_max_MPa=round(float(p.max()), 1),
                     q_max_m3min=round(float(q.max()), 2), c_max_kgm3=round(float(c.max())), prop_t=round(float(g.m_prop_t.max()), 1),
                     frac_time_at_pmax=round(clamp, 2), flag=FLAG.get(k, ""), t_sand_start_s=s0, t_sand_cut_s=tcut,
                     t_rate_collapse_s=trate, t_pmax_s=float(ts[ip]), tau_s=tau))
S = pd.DataFrame(rows); S.to_csv(os.path.join(OUT, "stages_summary.csv"), index=False)
print(S[["stage", "label", "dur_min", "p_max_MPa", "prop_t", "tau_s"]].to_string(index=False))

# stage depths and perforations from the Final Frac Summary
xls = glob.glob(os.path.join(SRC, "**", "NNE MIP 5H Final Frac Summary*.xls"), recursive=True)
if not xls:
    sys.exit("Final Frac Summary .xls not found; stage depths not written")
d = pd.read_excel(xls[0], sheet_name="Frac Summary", header=None)
lab = {str(d.iat[i, 0]).strip(): i for i in range(14, 93)}
Z = []
for j in range(3, d.shape[1]):
    k = d.iat[lab["Stage Number"], j]
    if not isinstance(k, (int, float)) or pd.isna(k):
        continue
    cl = [d.iat[lab[f"Cluster {c} Top TD"], j] for c in range(1, 8)]
    cl = [float(x) for x in cl if isinstance(x, (int, float)) and x > 0]
    if not cl:
        continue
    Z.append(dict(stage=int(k), md_top=min(cl) * FT, md_bot=max(cl) * FT, clusters=len(cl), shots=d.iat[lab["Total Shots"], j],
                  hole_in=d.iat[lab["Hole Size (in)"], j]))
pd.DataFrame(Z).to_csv(os.path.join(OUT, "stage_depth.csv"), index=False)
print(f"wrote {len(S)} stages and {len(Z)} stage depths to {os.path.abspath(OUT)}")
