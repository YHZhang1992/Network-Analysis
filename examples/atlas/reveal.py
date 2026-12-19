# Recover Boolean update rules and compare with pairwise correlation.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: python examples/atlas/reveal.py
# Requires: Python standard library.

# A complete toy truth table of four abstract switches. Exact, noise-free case.
from collections import Counter
from itertools import combinations, product
from math import log2
from pathlib import Path
from statistics import correlation
import csv

out = Path("atlas_reveal")
out.mkdir(exist_ok=True)
states = list(product([0,1],repeat=4))
following = [(a^b,c,a&d,1-b) for a,b,c,d in states]
def entropy(values):
    counts = Counter(values)
    n = sum(counts.values())
    return -sum((v/n)*log2(v/n) for v in counts.values())

def parents(target):
    # I(parents;Y)=H(Y) iff H(Y|parents)=0 on the observed truth table.
    for k in range(5):
        found = []
        for cols in combinations(range(4),k):
            inputs = [tuple(row[j] for j in cols) for row in states]
            mutual = entropy(inputs)+entropy(target)-entropy(zip(inputs,target))
            if abs(mutual-entropy(target)) < 1e-10:
                found.append((cols,dict(zip(inputs,target))))
        if found:
            return found
    raise ValueError("No exact model")
targets = list(zip(*following))
assert parents(targets[0])[0][0]==(0,1)
with (out/"transitions.csv").open("w",newline="") as f:
    w = csv.writer(f)
    w.writerow(["a","b","c","d","next_a","next_b","next_c","next_d"])
    w.writerows(a+b for a,b in zip(states,following))
with (out/"rules.csv").open("w",newline="") as f:
    w = csv.writer(f)
    w.writerow(["target","parents","truth_table","lag_correlations_a_to_d"])
    for j,y in enumerate(targets):
        cor = [round(correlation(x,y),4) for x in zip(*states)]
        for inputs,rule in parents(y):
            w.writerow([j,inputs,rule,cor])
            print("target",j,"inputs",inputs,"correlations",cor)

