# Protocol amendments, made after seeing exclusion counts and BEFORE computing any outcome statistic (2026-11-30, Chat 4)

**A1 (bug fix).** In 93% of sampled cases anestart < 0, meaning the recording starts after induction. In 25% of cases anestart + 15 min < 0, so the frozen code (and pft_k10.py) indexed the arrays with a negative start. Python returned an empty segment: 314/860 cases became 'no_co2'. In 5 cases with a negative window end, it read data from the end of the recording instead. Fix: the window start is clipped to the recording start, w0 = max(anestart+15 min, 0), and a window shorter than 60 s is 'no_window'. The 7d window definition is unchanged; the code now implements it.

**A2 (PIP stability rule).** In 107 cases PIP_MBAR numerics begin several minutes after the CO2 waveform, so PIP is absent in the first 5 min of the window (PRE_RUN_NOTES item 4 excluded these). Fix: 'first 5 min' = the first 5 min of recorded PIP inside the window. Cases with no PIP at all in the window are still excluded. The >30% threshold is unchanged.

SIIIn, the breath rules, the >=150-breath rule, thresholds, seeds, sample and models are all unchanged. The primary analysis uses v1.1; the as-frozen v1.0 run is reported as a sensitivity analysis.
