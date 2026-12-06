#!/usr/bin/env python3
"""Compare two PanSim stdout statistics tables (golden references or --keep outputs).

usage: compare_stdout.py OLD.stdout NEW.stdout
Prints the first day the tables differ, cumulative infections (INF) at the end, and the peak of
currently infectious agents (I1..I6), for both runs.
"""
import sys


def table(path):
    header, rows = None, []
    for line in open(path):
        cols = line.rstrip("\n").split("\t")
        if cols[0] == "S" and len(cols) > 10:
            header = cols
        elif header and len(cols) == len(header) and cols[0].isdigit():
            rows.append(dict(zip(header, cols)))
    return header, rows


def summary(rows):
    inf_cols = [c for c in rows[0] if c.startswith("I") and c[1:2].isdigit()]
    current = [sum(int(r[c]) for c in inf_cols) for r in rows]
    peak_day = max(range(len(current)), key=current.__getitem__)
    return int(rows[-1]["INF"]), max(current), peak_day


def main():
    _, a = table(sys.argv[1])
    _, b = table(sys.argv[2])
    first = next((d for d, (x, y) in enumerate(zip(a, b)) if x != y), None)
    ia, pa, da = summary(a)
    ib, pb, db = summary(b)
    print("first differing day: %s" % ("none" if first is None else first))
    print("cumulative infections at end: %d -> %d (%+.1f%%)" % (ia, ib, 100.0 * (ib - ia) / max(ia, 1)))
    print("peak infectious: %d on day %d -> %d on day %d" % (pa, da, pb, db))


if __name__ == "__main__":
    main()
