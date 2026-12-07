"""Screenout and cut-short detection on MIP-5H with D1 (constant-rate surface pressure rise) and
D4 (rate of the friction-corrected net pressure). Thresholds give a false-alarm rate of 0.10 per normal stage;
an event counts as detected if the criterion crosses within 30 min before the event time.
Also scores the same thresholds against pressure-derived event times (pressure peak, steepest 1-min rise)."""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import sitrack as st


def relabel(S, how):
    P = {r["key"]: r["P"] for r in st.stages()}; out = {}
    for k, s in S.items():
        s2 = dict(s)
        if s["tau"] is not None:
            tb, p = s["tb"], P[k]; m = (tb >= s["tau"] - 3600) & (tb <= s["tau"] + 900) & np.isfinite(p)
            if how == "pressure peak":
                tp = tb[m][np.argmax(p[m] >= np.nanmax(p[m]) - 0.5)]
            else:
                m2 = (tb >= s["tau"] - 1800) & (tb <= s["tau"] + 300); idx = np.where(m2)[0]; idx = idx[idx >= 6]
                tp = tb[idx[np.nanargmax(p[idx] - p[idx - 6])]]
            w = s["win"].copy() | ((tb >= tb[s["win"]].min()) & (tb < tp)) if s["win"].any() else s["win"]
            s2["tau"] = tp; s2["win"] = w & (tb < tp)
        out[k] = s2
    return out


S = st.scored()
n_norm = sum(s["tau"] is None for s in S.values()); n_ev = sum(s["tau"] is not None for s in S.values())
print(f"stages scored: {len(S)} ({n_norm} normal, {n_ev} events)")
rows = []
for lab, X in (("crew", S), ("pressure peak", relabel(S, "pressure peak")), ("steepest rise", relabel(S, "steepest rise"))):
    for m in ("D1", "D4"):
        r, (fa, nf, nn), thr = st.evaluate(X, m)
        L = [v for _, v in r if v is not None]
        rows.append(dict(event_time=lab, criterion=m, threshold=round(float(thr), 3), FAR=f"{nf}/{nn}", detected=f"{len(L)}/{len(r)}",
                         median_lead_min=round(float(np.median(L)), 1) if L else np.nan,
                         detected_stages=[k for k, v in r if v is not None]))
T = pd.DataFrame(rows)
pd.set_option("display.width", 200); print(T.to_string(index=False))
os.makedirs(os.path.join(st.ROOT, "results"), exist_ok=True)
T.to_csv(os.path.join(st.ROOT, "results", "detection.csv"), index=False)
