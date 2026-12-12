#!/usr/bin/env python3
"""
a118478_threshold_tree.py -- threshold-directed CRT exclusion tree for A118478.

Claim certified: no k in [1, T] has P_r | k(k+1)   (equivalently A118478(r) > T).

Every admissible k satisfies k = 0 or -1 mod each of the first r primes.
Primes are introduced in DESCENDING order, so the partial modulus M grows as
fast as possible. Each level doubles the residue list (two CRT lifts per node).
As soon as M > T, each residue a < M is the only integer <= T in its class,
so the tree stops branching. The surviving candidates 1 <= a <= T are then
tested directly against the remaining (small) primes.

Tree size is about 2^(s*+1), where s* = number of largest primes whose
product first exceeds T. With threshold-only targets for Track 1 this is
2^17 .. 2^20 nodes at orders 26..45.

Usage:
  python3 a118478_threshold_tree.py R LOGT           # certify A118478(R) > exp(LOGT)
  python3 a118478_threshold_tree.py R --exact K      # positive control: min admissible k <= K
"""
import sys
from math import log, exp, isqrt

def first_primes(r):
    out, n = [], 2
    while len(out) < r:
        if all(n % p for p in out if p * p <= n): out.append(n)
        n += 1
    return out

def tree(r, T):
    ps = sorted(first_primes(r), reverse=True)
    res, M, s, nodes = [0], 1, 0, 0
    while M <= T and s < r:
        p = ps[s]; Minv = pow(M, -1, p); new = []
        for a in res:
            for t in (0, p - 1):
                new.append(a + M * (((t - a) * Minv) % p))
        nodes += len(new); res = new; M *= p; s += 1
    cand = [a for a in res if 1 <= a <= T]
    rest = ps[s:]
    hits = [a for a in cand if all(a % p in (0, p - 1) for p in rest)]
    return s, nodes, len(cand), sorted(hits)

if __name__ == '__main__':
    r = int(sys.argv[1])
    if sys.argv[2] == '--exact':
        T = int(sys.argv[3])
    else:
        T = int(exp(float(sys.argv[2])))   # float exp: fine for experiments; a certificate must use an exact integer T
    s, nodes, ncand, hits = tree(r, T)
    print(f'r={r} log T={log(T):.3f}: depth {s}, nodes {nodes} (2^{log(nodes, 2):.1f}), '
          f'candidates <= T: {ncand}, admissible: {len(hits)}')
    print('CERTIFIED: A118478(r) > T' if not hits else f'minimum admissible k <= T: {hits[0]}')