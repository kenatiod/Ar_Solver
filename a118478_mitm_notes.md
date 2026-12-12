# A118478 meet-in-the-middle solver — notes (2026-12-12)

Program: `a118478_mitm.c` (Claude; delivered to Ken for runs on the 32 GB Mac).

## Method
- Admissible k mod P_r correspond to subsets S of the first r primes (k = -1 mod p for p in S, k = 0 otherwise).
  k(S) = P - s(S), where s(S) = sum_{i in S} E_i mod P and E_i is the CRT idempotent. So A118478(r) = P - max_{S nonempty} s(S).
- Split the primes into Y (b), Z (c) and chunk bits H (h = r - b - c). Y and Z subset sums are exact multi-limb integers, sorted.
- For each H-subset (base), Z + base mod P is two sorted runs. Each run is merged against Y with one descending pointer: for each x, take the largest y <= P - 1 - x.
- Y contains 0 (the empty subset), so a non-wrapping partner always exists. A wrapping partner never beats y = 0.
- Cost per chunk: O(|Y| + |Z|). Memory: (2^b + 2^c)(limbs + 1) * 8 bytes.
- Witness check: k mod p_i is p_i - 1 for i in S and 0 otherwise.

## Validation
- r = 1..11 agree with brute force.
- r = 13, 14, 27, 28, 36..44 agree with the OEIS b-file, which runs to n = 44.
- Chunked splits (cap 8 for r = 12..40; cap 21 for r = 45, 46) agree with unsplit runs.
- New values, both cross-checked by two different splits:
  - A118478(45) = 700936887341021660629271349633516907393272943414676792343665052255 (log 151.615)
  - A118478(46) = 68979941211663467981891685180356798343731381481900118460455756739439 (log 156.204)

## Reach (cap 27)
- Through r = 54: one chunk, about 14 GB at r = 54.
- r = 60: 64 chunks. r = 66: 4096 chunks. r = 70: 65536 chunks, at 16–18 GB.
- Rough cost is a few seconds per 2^28-step chunk per core. That puts r ≈ 66 at minutes to tens of minutes and r ≈ 70 at hours.
- Track 1 closure targets: r_tail = 47 for (κ, C, B) = (2, 6, 0) and 62 for (2, 6, 20). Both are within reach.

## Certification note
- The witness only certifies the upper bound, A118478(r) ≤ k.
- The lower bound, which Track 1 closure needs, rests on the MITM coverage argument. GPT-6 plans to formalize the CRT decomposition and the coverage in Lean.
- A checkable certificate would have to be replayable. Options: a re-run under an independent implementation, or a Lean-verified kernel over the split lists.

## Rosser–Schoenfeld range correction
- θ(x) > x(1 - 1/(2 log x)) does NOT hold from x ≥ 41. It fails at x = 41, where θ(41) = 33.3 < 35.5, and keeps failing just below primes up to 557. It holds for x ≥ 563.
- θ(x) > x(1 - 1/log x) does hold for x ≥ 41 (numerically confirmed here up to 5000).
- The monotone normalized-tail lemma should use one of these two valid forms.