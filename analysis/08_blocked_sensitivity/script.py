"""
Site-blocked sensitivity analysis for the pooled plastic vs. planktonic tests
(Shannon diversity, WHO-listed species, ESKAPEE abundance).

Usage: python analysis/08_blocked_sensitivity/script.py

The tests reported for Fig. 3E, Fig. 5A and the all-sites bar of Fig. 5B pool
all 24 libraries and compare 12 plastic-bound with 12 planktonic samples. The
null distribution of that comparison treats every library as exchangeable, so
it ignores the fact that libraries are nested within four sampling sites. This
script repeats each comparison against a site-blocked null and reports both
p-values side by side.

The test statistic is unchanged. The Mann-Whitney U statistic is a monotone
function of the rank sum of one group, so permuting labels and recomputing the
rank sum permutes U. Only the null model differs.

Null model: sample type has no effect, so within each site the six libraries
(3 plastic + 3 planktonic) are relabelled, three as plastic and three as
planktonic. Each site admits C(6,3) = 20 relabellings, giving 20^4 = 160,000
in total. All of them are enumerated, so the blocked p-value is exact and no
seed is required.

Two-sided p = share of relabellings whose statistic is at least as far from
the centre of the null distribution as the observed statistic. The centre is
taken as the median of the permuted statistics, matching the convention used
in the other permutation tests in this repository.

INPUT
    data/counts.csv

OUTPUT (in analysis/08_blocked_sensitivity/output/)
    blocked_sensitivity.tsv   per analysis: pooled p, blocked p, and for the
                              species tests the Benjamini-Hochberg q of each
"""
import os
import itertools
import numpy as np, pandas as pd
from scipy.stats import rankdata, mannwhitneyu

OUT = "analysis/08_blocked_sensitivity/output"   # run from the repository root

SITES = ["R1", "R2", "S1", "Sc"]

# Species in Fig. 5A, in figure order.
FIG5A = ["Legionella clemsonensis", "Legionella pneumophila",
         "Legionella spiritensis", "Acinetobacter haemolyticus",
         "Aeromonas caviae", "Aeromonas dhakensis", "Aeromonas hydrophila",
         "Aeromonas media", "Aeromonas salmonicida", "Aeromonas veronii",
         "Klebsiella oxytoca", "Acinetobacter baumannii",
         "Klebsiella pneumoniae", "Pseudomonas aeruginosa",
         "Staphylococcus aureus", "Escherichia coli"]
ESKAPEE_SPECIES = ["Enterococcus faecium", "Staphylococcus aureus",
                   "Klebsiella pneumoniae", "Acinetobacter baumannii",
                   "Pseudomonas aeruginosa", "Enterobacter cloacae",
                   "Escherichia coli"]

# --- table, with sequencing labels converted to manuscript labels ------------
k = pd.read_csv("data/counts.csv")
libs = [c for c in k.columns if c[0] in "RS" and len(c) == 4]
# Sequencing labels (R2 = R1, R3 = R2, S1P4 = S1P1)
ren = dict((c, c) for c in libs)
if any(c.startswith("R3") for c in libs):
    for c in libs:
        n_ = "R1" + c[2:] if c.startswith("R2") else "R2" + c[2:] if c.startswith("R3") else c
        ren[c] = "S1P1" if n_ == "S1P4" else n_
X = k[libs].fillna(0).astype(float)
X.columns = [ren[c] for c in libs]
X = X[sorted(X.columns)]
assert X.shape[1] == 24, f"expected 24 libraries, found {X.shape[1]}"
species = k["species"].astype(str).str.strip()

sm = list(X.columns)
site = np.array([s[:2] for s in sm])
typ = np.array([s[2] for s in sm])
plastic = typ == "P"
total = X.sum(axis=0).to_numpy()

# --- every within-site relabelling, as a 160,000 x 24 boolean matrix --------
per_site = [[set(c) for c in itertools.combinations(np.where(site == s)[0], 3)]
            for s in SITES]
n_perm = int(np.prod([len(p) for p in per_site]))
L = np.zeros((n_perm, 24), bool)
for i, combo in enumerate(itertools.product(*per_site)):
    L[i, list(set().union(*combo))] = True
assert n_perm == 20 ** 4


def blocked_p(values):
    """Two-sided p for plastic vs. planktonic under the site-blocked null."""
    r = rankdata(values)
    null = L @ r                      # rank sum of the 'plastic' group
    obs = plastic @ r
    centre = np.median(null)
    return float(np.mean(np.abs(null - centre) >= abs(obs - centre) - 1e-9))


def pooled_p(values):
    """Two-sided Mann-Whitney U p, all 24 libraries treated as exchangeable."""
    return float(mannwhitneyu(values[plastic], values[~plastic],
                              alternative="two-sided").pvalue)


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1)
    return out


rows = []

# --- Shannon diversity, all sites (Fig. 3E) ---------------------------------
rel = (X.to_numpy() / total).T
H = np.array([-(p[p > 0] * np.log(p[p > 0])).sum() for p in rel])
rows.append(dict(analysis="Shannon diversity, all sites", taxon="",
                 pooled_p=pooled_p(H), blocked_p=blocked_p(H)))

# --- ESKAPEE abundance, all sites (Fig. 5B) ---------------------------------
esk = species.isin(ESKAPEE_SPECIES).to_numpy()
cpm = X.to_numpy()[esk].sum(axis=0) / total * 1e6
rows.append(dict(analysis="ESKAPEE abundance, all sites", taxon="",
                 pooled_p=pooled_p(cpm), blocked_p=blocked_p(cpm)))

# --- WHO-listed species (Fig. 5A) -------------------------------------------
sp_rows = []
for name in FIG5A:
    m = (species == name).to_numpy()
    if not m.any():
        raise SystemExit(f"{name} not found in counts.csv")
    ra = X.to_numpy()[m].sum(axis=0) / total * 100
    sp_rows.append(dict(analysis="WHO-listed species", taxon=name,
                        pooled_p=pooled_p(ra), blocked_p=blocked_p(ra)))
sp = pd.DataFrame(sp_rows)
sp["pooled_q"] = bh(sp["pooled_p"])
sp["blocked_q"] = bh(sp["blocked_p"])

out = pd.concat([pd.DataFrame(rows), sp], ignore_index=True)
os.makedirs(OUT, exist_ok=True)
out.to_csv(f"{OUT}/blocked_sensitivity.tsv", sep="\t", index=False,
           float_format="%.6g")

pd.set_option("display.width", 140)
print(f"exact within-site relabellings: {n_perm:,}\n")
print(out.round(6).to_string(index=False))
print(f"\nspecies significant (q < 0.05): pooled {(sp.pooled_q < 0.05).sum()}/16"
      f", blocked {(sp.blocked_q < 0.05).sum()}/16")
changed = sp.taxon[(sp.pooled_q < 0.05) != (sp.blocked_q < 0.05)].tolist()
print("species changing significance:", ", ".join(changed) if changed else "none")
print(f"\nsaved {OUT}/blocked_sensitivity.tsv")
