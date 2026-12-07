# Shut-in-based friction tracking: code for the public MSEEL MIP-5H well

This repository has the code for the public-well part of the paper

> Liu, S. and Hou, B. A Shut-In-Based Friction-Tracking Method for Bottomhole Net Pressure and Screenout Prediction in Multistage Fracturing. *SPE Journal* (under review, manuscript SJ-1026-0027).

The method uses the end-of-stage shut-in of each stage to measure the friction coefficient,
k = (p_pre − p_ISIP) / q_pre^1.75. The next stage then uses that coefficient. Together with the wellbore-column
hydrostatic, which comes from the pumped proppant history, this gives a bottomhole net-pressure record during pumping.
The calculation only uses information that is already available when the stage starts.

The paper also uses two field data sets that are not public, a lacustrine shale oil play and a marine shale gas play. Their data and code paths
are not included. Every number in this repository comes from the public Marcellus well MIP-5H of the
Marcellus Shale Energy and Environment Laboratory (MSEEL).

Repository: https://github.com/liushan0311/shutin-friction-tracking

## What the scripts reproduce

| Script | Result in the paper |
|---|---|
| `scripts/prepare.py` | 1-Hz SI stage records, operator event labels and event times, and stage depths |
| `scripts/friction_transfer.py` | Previous-stage transfer on MIP-5H (26 transfers: MAE 6.68 MPa, bias +2.30 MPa), the first-stage, median-of-three and no-friction baselines, and the flag rule |
| `scripts/standard_model.py` | Standard friction model (Haaland pipe friction with drag reduction plus Crump–Conway perforation friction), MAE 7.26 MPa at DR 0.7 and Cd 0.85, with the full DR/Cd grid |
| `scripts/detection.py` | D1 and D4 on MIP-5H at a false-alarm rate of 0.10 per normal stage, scored against crew-derived and pressure-derived event times (both 3/13 with crew times) |
| `scripts/propagation.py` | Monte Carlo propagation of the transfer error and ±30 % slurry bounds into D4 |
| `scripts/vendor_bhp.py` | Shows that the service company's real-time BH_PRESS channel is surface pressure plus hydrostatic, with no friction term |

`propagation.py` draws the transfer error from the 26 MIP-5H transfers only. The paper draws it from all 201 transfers in the
three data sets. Both give 0–6 detections out of 13, with a median lead of 1.9 min.

## Running

Python 3.10 or later.

```bash
pip install -r requirements.txt
```

Download the data as described in [`data/README.md`](data/README.md) and extract the zip files into one folder, for example `data/raw/`. Then:

```bash
python scripts/prepare.py data/raw
python scripts/friction_transfer.py
python scripts/standard_model.py
python scripts/detection.py
python scripts/propagation.py
python scripts/vendor_bhp.py data/raw
```

Or run everything with `bash run_all.sh data/raw`. All scripts together run in under a minute.

## Layout

```
src/sitrack.py        shut-in detection, friction coefficient, column hydrostatic, criteria D1-D4, scoring
scripts/              one script per result
data/README.md        where to get the public data
data/processed/       written by prepare.py (not tracked)
results/              CSV outputs (not tracked)
```

## Data licence and citation

The MIP-5H data are public and come from the U.S. DOE National Energy Technology Laboratory Energy Data eXchange (EDX), MSEEL project.
If you use them, please cite MSEEL and EDX as described on the EDX page.

## Licence

The code is released under the MIT licence (see `LICENSE`).
