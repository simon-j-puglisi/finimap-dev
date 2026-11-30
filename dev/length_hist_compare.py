#!/usr/bin/env python3
"""Compare the exact finimizer length distribution of a collection's k-mer positions
(finimizer_matrix --length-histogram) with pa-bench's sample of 50,000 31-mers (colorsim.json).

  length_hist_compare.py NAME lengths.tsv [colorsim.json]

Prints, for each weighting, the share of k-mers with a short finimizer (at most 16 bases) and
with one of 23 bases or more, and the largest difference per length from the sample.
"""
import csv
import json
import os
import sys


def shares(h):
    t = float(sum(h.values()))
    return {L: v / t for L, v in h.items()}


def main():
    name, tsv = sys.argv[1], sys.argv[2]
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    col = lambda c: dict((int(r["length"]), int(r[c])) for r in rows)
    w = {"distinct finimizers": col("distinct_finimizers"),
         "positions, forward": col("forward_positions"),
         "positions, both strands": dict((int(r["length"]), int(r["forward_positions"]) + int(r["reverse_positions"])) for r in rows),
         "genome x distinct k-mer": col("genome_kmers")}
    if len(sys.argv) > 3 and os.path.exists(sys.argv[3]):
        d = json.load(open(sys.argv[3]))
        w["sample of 50,000 (colorsim)"] = dict((int(L), v) for L, v in d["finimizer_lengths_kmers"].items())
    print("== %s" % name)
    for k, h in w.items():
        s = shares(h)
        print("  %-28s total %15d   short (<=16) %5.1f%%   >=23 %5.1f%%" % (
            k, sum(h.values()), 100 * sum(v for L, v in s.items() if 1 <= L <= 16), 100 * sum(v for L, v in s.items() if L >= 23)))
    if "sample of 50,000 (colorsim)" in w:
        s0 = shares(w["sample of 50,000 (colorsim)"])
        for k in ("positions, forward", "positions, both strands", "genome x distinct k-mer"):
            s = shares(w[k])
            diff = max((abs(s.get(L, 0) - s0.get(L, 0)), L) for L in set(s) | set(s0))
            print("  largest difference per length, sample vs %s: %.2f points (length %d)" % (k, 100 * diff[0], diff[1]))
    print("  " + json.dumps({"name": name, "finimizer_lengths_distinct": w["distinct finimizers"],
                              "finimizer_lengths_kmers": w["positions, both strands"],
                              "finimizer_lengths_kmers_forward": w["positions, forward"],
                              "finimizer_lengths_genome_kmers": w["genome x distinct k-mer"]}, sort_keys=True))


if __name__ == "__main__":
    main()
