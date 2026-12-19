#!/usr/bin/env python3
"""Build the MovieLens key trace: one line per rating, in the file order of ratings.csv; the key is the movie,
renumbered densely 0,1,2,... in order of first appearance. usage: make_trace.py ratings.csv out.txt"""

import csv
import sys

ids = {}
out = []
for r in csv.DictReader(open(sys.argv[1], newline="")):
    out.append(ids.setdefault(r["movieId"], len(ids)))
open(sys.argv[2], "w").write("".join("%d\n" % k for k in out))
print("events", len(out), "distinct keys", len(ids))
