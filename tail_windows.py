#!/usr/bin/env python3
"""
tail_windows.py -- parameter windows for the TAIL effective-x1z hypothesis of PR #36.

TailEffectiveX1Z R k C B :  for every m >= 1 with P+(m(m+1)) > p_R,
                             log m <= C * P+^(1/k) + B.
Consistency needs B >= BminTail(k,C,R) = max over known pairs with P+ > p_R of
    [log m - C * P+^(1/k)].
Closure (via tail separation) needs  C p_r^(1/k) + B < log A118478(r)  for all r > R.
This program takes ALL known pairs (iota hits files, columns m and level) and the
A118478 b-file, and prints the best window over a (k, C) grid for each R.

Usage: python3 tail_windows.py b118478_1_66.txt iota_min_hits_40.csv [more.csv ...]
"""
import sys, csv, math
def primes(n):
    out, k = [], 2
    while len(out) < n:
        if all(k % p for p in out if p * p <= k): out.append(k)
        k += 1
    return out
P = primes(20000)
th = [0.0]
for p in P: th.append(th[-1] + math.log(p))
A = {}
for line in open(sys.argv[1]):
    s = line.split()
    if len(s) >= 2 and s[0].isdigit(): A[int(s[0])] = int(s[1])
top = max(A)
best = {}            # level -> largest m with exactly that level
for fn in sys.argv[2:]:
    for row in csv.DictReader(open(fn)):
        lv, m = int(row['level']), int(row['m'])
        if m > best.get(lv, 0): best[lv] = m
def floor_log(r): return math.log(A[r]) if r <= top else th[r] / 2 - math.log(2)
def bmax(k, C, R): return min(floor_log(r) - C * P[r-1] ** (1/k) for r in range(R + 1, 3000))
def bmin_tail(k, C, R):
    v = [math.log(m) - C * P[lv-1] ** (1/k) for lv, m in best.items() if lv > R]
    return max(v) if v else -math.inf
print(f'{len(best)} levels with pairs; A118478 data to r = {top}')
print(f"{'R':>3} {'best window':>11} {'(k, C)':>14} {'B range':>18}")
for R in range(13, 26):
    cands = []
    for k in (1.1, 1.25, 1.5, 1.75, 2, 2.5, 3):
        for C in [x / 4 for x in range(1, 41)]:
            lo, hi = bmin_tail(k, C, R), bmax(k, C, R)
            cands.append((hi - lo, k, C, lo, hi))
    w, k, C, lo, hi = max(cands)
    print(f'{R:>3} {w:>11.1f} {str((k, C)):>14}   [{lo:6.1f}, {hi:6.1f}]')