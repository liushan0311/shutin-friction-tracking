"""Shut-in-based friction tracking and screenout criteria for the public MSEEL MIP-5H well.

All quantities are SI: time s, pressure MPa, rate m3/min, proppant concentration kg/m3, depth m.
The friction coefficient of stage i is k_i = (p_pre - p_ISIP) / q_pre**1.75 from its end-of-stage shut-in;
stage i+1 uses k_i throughout (no information from the target stage is used).
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PROC = os.environ.get("SITRACK_DATA", os.path.join(ROOT, "data", "processed"))
G, RHO_W, RHO_P = 9.81, 1000.0, 2650.0
TVD = 2301.0          # MIP-5H true vertical depth of the lateral, m
EXPONENT = 1.75


# ---------------------------------------------------------------- reading
def read_stage(k):
    """1-Hz record of stage k after range checks; returns t, p, q, c (surface conc.), cbh (bottomhole conc.)."""
    g = pd.read_csv(os.path.join(PROC, "stages", f"mip5h_stage{k:02d}.csv.gz")).dropna(subset=["t_s"])
    q = pd.to_numeric(g.q_m3min, errors="coerce").astype(float).copy()
    if np.nanmax(q) > 25:
        return None
    cap = min(25.0, 1.2 * np.nanpercentile(q, 99)); q[(q > cap) | (q < 0)] = np.nan
    c = pd.to_numeric(g.c_kgm3, errors="coerce").astype(float).copy(); c[(c > 1200) | (c < 0)] = np.nan
    p = pd.to_numeric(g.p_MPa, errors="coerce").astype(float).copy(); p[(p > 160) | (p < -1)] = np.nan
    return (g.t_s.values.astype(float), p.interpolate(limit=30).values,
            np.nan_to_num(q.interpolate(limit=30).values), np.nan_to_num(c.interpolate(limit=30).values))


def summary():
    return pd.read_csv(os.path.join(PROC, "stages_summary.csv"))


def depths():
    return pd.read_csv(os.path.join(PROC, "stage_depth.csv"))


# ---------------------------------------------------------------- shut-in
def shutin(t, p, q):
    """Last end-of-stage shut-in. Pre window: 30 s before the rate decline begins.
    ISIP window: 10-30 s after the rate reaches zero."""
    idx = [i for i in range(120, len(q) - 40) if q[i - 1] > 5 and np.all(q[i - 120:i] > 5) and q[i] <= 5]
    for i in reversed(idx):
        j = i
        while j < len(q) - 35 and q[j] > 0.5 and t[j] - t[i] < 60:
            j += 1
        s = i
        while s - 5 > 35 and q[s - 5] - q[s] > 0.2:      # walk back to the start of the rate decline
            s -= 5
        pre = (t >= t[s] - 30) & (t < t[s]); post = (t >= t[j] + 10) & (t <= t[j] + 30)
        if q[j] <= 0.5 and post.sum() > 10 and np.nanmax(q[post]) < 0.5:
            d = dict(i=i, s=s, p_pre=np.nanmedian(p[pre]), q_pre=np.nanmedian(q[pre]), isip=np.nanmedian(p[post]))
            if d["q_pre"] < 3 or not (0 < d["p_pre"] - d["isip"] < 90):
                return None
            return d
    return None


def friction_table():
    """One row per stage with a usable shut-in: measured friction drop dP, coefficient kf,
    previous-stage coefficient kp and its prediction pr = kp * q_pre**1.75."""
    rows = []
    for k in summary().stage.astype(int):
        d = read_stage(k)
        if d is None:
            continue
        t, p, q, c = d; si = shutin(t, p, q)
        if si:
            dP = si["p_pre"] - si["isip"]
            rows.append(dict(k=k, q_pre=si["q_pre"], p_pre=si["p_pre"], isip=si["isip"], dP=dP, kf=dP / si["q_pre"] ** EXPONENT))
    D = pd.DataFrame(rows).sort_values("k").reset_index(drop=True)
    D["kp"] = D.kf.shift(1); D["pr"] = D.kp * D.q_pre ** EXPONENT
    return D


# ---------------------------------------------------------------- column and blocks
def column(t, q, c, vw):
    """Mean proppant concentration of the wellbore column (plug flow) from the pumped history; vw = wellbore volume, m3."""
    V = np.cumsum(q / 60 * np.r_[0, np.diff(t)]); M = np.cumsum(q / 60 * np.r_[0, np.diff(t)] * c)
    return (M - np.interp(V - vw, V, M, left=0.0)) / vw


def blocks(t, x, dt=10.0):
    e = np.arange(t[0], t[-1] + dt, dt); i = np.digitize(t, e) - 1; n = len(e) - 1
    s = np.bincount(i, weights=np.nan_to_num(x), minlength=n + 1)[:n]
    c = np.bincount(i, weights=np.isfinite(x) * 1.0, minlength=n + 1)[:n]
    return e[:-1], np.where(c > 0, s / np.maximum(c, 1), np.nan)


# ---------------------------------------------------------------- stage series
_cache = {}


def stages():
    """10-s series for every stage that has a previous-stage coefficient.
    The wellbore volume is set from the lag between surface and bottomhole concentration channels."""
    if "ms" in _cache:
        return _cache["ms"]
    out = []; kp = np.nan
    for r in summary().sort_values("stage").itertuples():
        k = int(r.stage)
        g = pd.read_csv(os.path.join(PROC, "stages", f"mip5h_stage{k:02d}.csv.gz")).dropna(subset=["t_s"])
        t, p = g.t_s.values, g.p_MPa.values
        q, c, cb = np.nan_to_num(g.q_m3min.values), np.nan_to_num(g.c_kgm3.values), np.nan_to_num(g.cbh_kgm3.values)
        best = max(range(60, 1500, 10), key=lambda L: np.corrcoef(c[:-L], cb[L:])[0, 1] if c[:-L].std() > 0 and cb[L:].std() > 0 else -1)
        vw = np.median(q[q > 2]) / 60 * best; cc = column(t, q, c, vw)
        hyd = (RHO_W + cc * (1 - RHO_W / RHO_P)) * G * TVD / 1e6
        si = shutin(t, p, q); ke = (si["p_pre"] - si["isip"]) / si["q_pre"] ** EXPONENT if si else np.nan
        if np.isfinite(kp):
            tb, P = blocks(t, p); _, Q = blocks(t, q); _, C = blocks(t, c); _, H = blocks(t, hyd); _, CC = blocks(t, cc)
            Q = np.nan_to_num(Q); C = np.nan_to_num(C); sand = np.where(C > 30)[0]
            win = np.zeros(len(P), bool)
            if len(sand):
                win[sand[0]:sand[-1] + 1] = True
            tau = r.tau_s if r.label != "normal" else None
            if tau is not None:
                win &= tb < tau
            out.append(dict(key=k, tb=tb, P=P, Q=Q, H=H, CC=np.nan_to_num(CC), kp=kp, win=win, tau=tau, label=r.label))
        if np.isfinite(ke):
            kp = ke
    _cache["ms"] = out
    return out


def criteria(r, k_arr, which=("D1", "D4")):
    """Criteria on 10-s blocks over a 5-min (30-block) lag.
    D1 constant-rate surface pressure rise; D2 same with column hydrostatic added; D3 Nolte log-log slope; D4 net-pressure rate.
    Net pressure here omits the closure stress (a constant per stage on this well), so D3 is not meaningful and is not used."""
    P, Q, H, tb = r["P"], r["Q"], r["H"], r["tb"]; n = len(P)
    pn = P + H - k_arr * Q ** EXPONENT
    M = {m: np.full(n, np.nan) for m in which}
    for j in range(30, n):
        if Q[j] > 2 and Q[j - 30] > 2:
            if abs(Q[j] - Q[j - 30]) / Q[j - 30] < 0.05:
                if "D1" in M: M["D1"][j] = (P[j] - P[j - 30]) / 5
                if "D2" in M: M["D2"][j] = (P[j] + H[j] - P[j - 30] - H[j - 30]) / 5
            if "D4" in M: M["D4"][j] = (pn[j] - pn[j - 30]) / 5
    return M, pn


def scored(kmul=None, which=("D1", "D4")):
    """kmul(stage, CC) -> multiplier array on the transferred coefficient (None = as published)."""
    S = {}
    for r in stages():
        m = np.ones(len(r["P"])) if kmul is None else kmul(r["key"], r["CC"])
        M, pn = criteria(r, r["kp"] * m, which)
        S[r["key"]] = dict(M=M, pn=pn, win=r["win"], tb=r["tb"], tau=r["tau"], label=r["label"])
    return S


# ---------------------------------------------------------------- scoring
def stage_max(s, m):
    return np.nanmax(np.r_[s["M"][m][s["win"]], -9e9])


def threshold(S, m, far_t=0.10):
    """Threshold giving a false-alarm rate of far_t on the normal stages."""
    mx = np.sort([stage_max(s, m) for s in S.values() if s["tau"] is None])
    return mx[-(int(far_t * len(mx)) + 1)]


def far(S, m, thr):
    v = [stage_max(s, m) > thr for s in S.values() if s["tau"] is None]
    return float(np.mean(v)), int(np.sum(v)), len(v)


def lead(s, m, thr, window=1800):
    """Minutes between the first crossing within the 30-min detection window and the event time; None if missed."""
    a = (np.nan_to_num(s["M"][m], nan=-9e9) > thr) & s["win"] & (s["tb"] >= s["tau"] - window)
    return float((s["tau"] - s["tb"][np.argmax(a)]) / 60) if a.any() else None


def evaluate(S, m, far_t=0.10):
    thr = threshold(S, m, far_t)
    res = [(k, lead(s, m, thr)) for k, s in S.items() if s["tau"] is not None]
    return res, far(S, m, thr), thr
