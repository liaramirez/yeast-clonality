#!/usr/bin/env python3
"""
Heterozygosity per sample and composition of pairwise discordance, from the
joint genotype table written by the pipeline (variants/genotypes.tsv).

Uses the same depth filters as clonality_metrics.py. Reports, per sample, the
heterozygous fraction on (i) all sites passing its own filters and (ii) sites
passing in every sample of --group; and, per pair, how discordant sites split
into het-vs-hom and opposite-homozygote classes.

usage: het_per_sample.py --genotypes results_raw/variants/genotypes.tsv \
                         --group Lev_1,Lev_2,Lev_3,Lev_4,Lev_5
"""
import argparse, itertools, statistics

CODE = {"0/0": 0, "0|0": 0, "0/1": 1, "0|1": 1, "1|0": 1, "1/1": 2, "1|1": 2}

p = argparse.ArgumentParser()
p.add_argument("--genotypes", required=True)
p.add_argument("--group", required=True)
p.add_argument("--min-dp", type=int, default=10)
p.add_argument("--max-dp-factor", type=float, default=2.0)
a = p.parse_args()

with open(a.genotypes) as fh:
    samples = fh.readline().rstrip("\n").split("\t")
    rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
idx = [samples.index(s) for s in a.group.split(",")]

def dp(f):
    d = f.split(":")[1] if ":" in f else "."
    return int(d) if d not in (".", "") else None

med = {i: statistics.median([d for d in (dp(r[i]) for r in rows) if d is not None]) for i in idx}

def gt(i, f):
    g, d = f.split(":")[0], dp(f)
    if g not in CODE or d is None or d < a.min_dp or d > a.max_dp_factor * med[i]:
        return None
    return CODE[g]

G = [{i: gt(i, r[i]) for i in idx} for r in rows]
common = [g for g in G if all(g[i] is not None for i in idx)]

print("sample\tsites\thet\thet_pct\tcommon_sites\thet_common\thet_common_pct")
for i in idx:
    own = [g[i] for g in G if g[i] is not None]
    com = [g[i] for g in common]
    h, hc = sum(x == 1 for x in own), sum(x == 1 for x in com)
    print(f"{samples[i]}\t{len(own)}\t{h}\t{100*h/len(own):.2f}\t{len(com)}\t{hc}\t{100*hc/max(len(com),1):.2f}")

print("\nsample_1\tsample_2\tsites\tdiscordant\thet_in_1_only\thet_in_2_only\topposite_hom")
for i, j in itertools.combinations(idx, 2):
    pairs = [(g[i], g[j]) for g in G if g[i] is not None and g[j] is not None]
    disc = [(x, y) for x, y in pairs if x != y]
    h1 = sum(x == 1 and y != 1 for x, y in disc)
    h2 = sum(y == 1 and x != 1 for x, y in disc)
    oh = sum({x, y} == {0, 2} for x, y in disc)
    print(f"{samples[i]}\t{samples[j]}\t{len(pairs)}\t{len(disc)}\t{h1}\t{h2}\t{oh}")
