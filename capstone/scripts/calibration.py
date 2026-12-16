"""Calibration helpers for the capstone.

calibration_points() is copied VERBATIM from the Module 6 Part 3 graded notebook
(modules/module 6/part3_crc/BIOT6900_Module6_Part3_Graded_CRC.ipynb, cell 18). It was written for a
binary outcome y: quantile bins of the prediction p, mean predicted vs mean observed per bin, keeping
bins with more than 5 people.

calibration_points_km() is the survival adaptation used in Phase 4. It keeps the same binning code but
replaces the observed rate y[m].mean() with the Kaplan-Meier event probability 1 - S(t) at the horizon.
A plain mean of event indicators is biased under censoring.
"""
import numpy as np
from lifelines import KaplanMeierFitter


def calibration_points(y, p, bins=5):
    edges = np.quantile(p, np.linspace(0,1,bins+1)); edges[-1]+=1e-9
    idx = np.clip(np.digitize(p, edges)-1, 0, bins-1)
    xs, ys = [], []
    for b in range(bins):
        m = idx==b
        if m.sum() > 5: xs.append(p[m].mean()); ys.append(y[m].mean())
    return np.array(xs), np.array(ys)


def calibration_points_km(time, event, p, horizon, bins=5):
    """p = predicted event probability by `horizon`. Returns per-bin mean predicted, KM observed,
    KM 95% CI (lower, upper) of the event probability, and n. Binning identical to calibration_points."""
    time, event, p = map(np.asarray, (time, event, p))
    edges = np.quantile(p, np.linspace(0,1,bins+1)); edges[-1]+=1e-9
    idx = np.clip(np.digitize(p, edges)-1, 0, bins-1)
    out = []
    for b in range(bins):
        m = idx==b
        if m.sum() > 5:
            km = KaplanMeierFitter().fit(time[m], event[m])
            s = float(km.survival_function_at_times(horizon).iloc[0])
            ci = km.confidence_interval_survival_function_
            row = ci[ci.index <= horizon].iloc[-1]
            out.append(dict(bin=b, n=int(m.sum()), events=int(event[m].sum()), pred=p[m].mean(),
                            obs=1 - s, obs_lo=1 - row.iloc[1], obs_hi=1 - row.iloc[0]))
    return out
