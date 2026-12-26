"""Turn pair overlap scores into the twin ranking: add the time-delay factor, false-alarm probability
against the O4a background, and the catalog-level expected number of chance pairs.

usage: python rank_twins.py all_pairs.csv background_o4a_pairs.csv time_delay_fit.json OUT.csv
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from time_delay import gap_days, log10_R

def add_blu(df, fit):
    df = df.copy()
    df["gap_days"] = [gap_days(a, b) for a, b in zip(df.event1, df.event2)]
    df["log10_R"] = log10_R(df.gap_days.values, fit)
    df["log10_BLU"] = df.log10_overlap + df.log10_R
    return df

if __name__ == "__main__":
    pairs, bgf, fitf, out = sys.argv[1:5]
    fit = json.load(open(fitf))
    bg = add_blu(pd.read_csv(bgf), fit).log10_BLU.values
    df = add_blu(pd.read_csv(pairs), fit)
    df["fpp"] = [(bg >= v).mean() for v in df.log10_BLU]
    df["chance_pairs_at_least_this_high"] = [(df.log10_BLU >= v).sum() for v in df.log10_BLU]  # filled below
    df["expected_chance_pairs"] = df.fpp * len(df)
    df["tier1"] = df.fpp < 0.01
    df = df.sort_values("log10_BLU", ascending=False)
    df.drop(columns=["chance_pairs_at_least_this_high"]).to_csv(out, index=False)
    print(len(df), "pairs; tier-1:", int(df.tier1.sum()), "; background 99th pct log10 BLU:", round(float(np.quantile(bg, .99)), 2))
