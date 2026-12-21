"""Gate 0: compare our overlap scores for O4a pairs against LVK's published PO values (zenodo 18163632)."""
import sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr

ours = pd.read_csv(sys.argv[1]); lvk = pd.read_csv(sys.argv[2], index_col=0); smap = pd.read_csv(sys.argv[3])
s2e = dict(zip(smap.superevent, smap.event))
lvk["e1"] = lvk.event1.map(s2e); lvk["e2"] = lvk.event2.map(s2e)
lvk = lvk.dropna(subset=["e1", "e2"])
key = lambda a, b: tuple(sorted((a, b)))
lv = {key(a, b): r for a, b, r in zip(lvk.e1, lvk.e2, lvk.log10Bo)}
ours["lvk"] = [lv.get(key(a, b), np.nan) for a, b in zip(ours.event1, ours.event2)]
m = ours.dropna(subset=["lvk"])
both = m[(m.lvk > -29.9) & (m.log10_overlap > -29.9)]
print("pairs matched:", len(m), " both above floor:", len(both))
print("spearman (all matched):", round(spearmanr(m.log10_overlap, m.lvk)[0], 3))
print("spearman (above floor):", round(spearmanr(both.log10_overlap, both.lvk)[0], 3), " pearson:", round(pearsonr(both.log10_overlap, both.lvk)[0], 3))
print("median offset ours-LVK (above floor, LVK>-5):", round((both[both.lvk > -5].log10_overlap - both[both.lvk > -5].lvk).median(), 2))
for k in (10, 20, 50):
    a = set(map(tuple, m.nlargest(k, "log10_overlap")[["event1", "event2"]].values))
    b = set(map(tuple, m.nlargest(k, "lvk")[["event1", "event2"]].values))
    print(f"top-{k} overlap with LVK top-{k}:", len(a & b))
print(m.nlargest(15, "lvk")[["event1", "event2", "log10_overlap", "lvk"]].to_string(index=False))
if len(sys.argv) > 4:
    m.to_csv(sys.argv[4], index=False)
