# Data: MSEEL MIP-5H (public)

The data come from the Marcellus Shale Energy and Environment Laboratory (MSEEL) on the U.S. DOE NETL Energy Data eXchange (EDX):
https://edx.netl.doe.gov/ (search for "MSEEL" and the well "MIP 5H"; the files are in the Completions folder of the MIP-5H well data).

Download these three files:

| File | Used for |
|---|---|
| `MIP_5H_Pump_Data_ASCII_Format.zip` | 1-Hz pump data of the 30 stages (`MIP 5H Stage <k> ASCII.txt`) |
| `MIP_5H_Treatment_Reports.zip` | `NNE MIP 5H Final Frac Summary 12-14-15.xls` (stage depths, shots, event rows) and `NNE MIP 5H Final Time Log 12-14-15.xls` |
| `Pump_data_for_MIP_5H_CSVandRDV_formats.zip` | Service-company CSV with the real-time BH_PRESS and NET_PRESS channels (only for `vendor_bhp.py`) |

Extract all three into one folder (for example `data/raw/`). The scripts search it recursively, so the original sub-folder names can stay.

## Event labels

The labels come from the operator's Final Frac Summary (the Screen Out and Cut Short rows), checked against the Final Time Log:

- screenout: stages 1, 4, 12, 28
- sand cut short because of high pressure: stages 2, 3, 5, 6, 11, 13, 16, 20, 23, 24, 25
- normal: the other 15 stages

The event time is the earlier of the final sand cut and a rate collapse with proppant in the wellbore. A rate collapse only counts
after at least 25 % of the stage proppant has been placed. Stage 1 was re-perforated mid-stage. The first attempt of stage 13 was
interrupted and restarted.

## Known issue in the source files

In the CSV package, only stages 1 and 10–13 can be read. The other CSV files are damaged in the source archive. The ASCII package
is complete and is the one used for every result except `vendor_bhp.py`.
