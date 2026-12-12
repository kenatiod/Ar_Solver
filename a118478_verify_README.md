# Independent A118478 verification

December 2026 — Ken Clements / ChatGPT

## Build and run on macOS (Apple silicon)

Install GMP with Homebrew if needed (`brew install gmp`). Then, from the folder containing the source and Ken's original `A118478_run_66.txt`:

```sh
clang++ -O3 -std=c++17 -pthread \
  -I"$(brew --prefix gmp)/include" \
  -L"$(brew --prefix gmp)/lib" \
  a118478_verify.cpp -lgmpxx -lgmp -o a118478_verify
./a118478_verify --self-test
set -o pipefail
./a118478_verify A118478_run_66.txt 54 66 --cap 29 --threads 10 2>&1 | tee verify_54_66.log
```

For a complete independent local check, replace `54 66` with `1 66`. For lower memory use `--cap 28`. Linux: use `g++ -O3 -std=c++17 -pthread a118478_verify.cpp -lgmpxx -lgmp -o a118478_verify` with GMP development headers installed.

Each entry contains two 64-bit words. With cap 29, the two largest lists use 16 GiB total; at order 66 there are 256 chunks. Cap 28 uses 8 GiB total and 1024 chunks. Memory estimates exclude process, thread, sorting and operating-system overhead. The checker does not checkpoint individual chunks; rerun an interrupted order. It does not require Claude's source or executable.

## What a PASS establishes

The candidate K is positive, less than the primorial P, and admissible. The checker visits every possible allocation that could produce a residue in [0,K]. Each surviving allocation is independently reconstructed by exact incremental CRT with GMP. A PASS requires zero smaller positive hits, exactly one claimed witness, exactly one zero residue, and complete chunk coverage. This is an independent computational check of minimality, not a Lean proof or independently verified kernel certificate.

The input file may contain two-column b-file rows or Claude's console output; other lines are ignored. All requested orders must be present, and duplicate parsed orders are rejected. A nonminimal admissible claim returns exit status 1 and prints the smaller minimum; a malformed or inadmissible claim or incomplete computation is fatal (exit status 2). PASS lines are printed only after the corresponding order's full scan completes.

## Why the filter is exhaustive

Let P be the product of the first r primes, and let d_i be the inverse of P/p_i modulo p_i. Put w_i=(p_i-d_i)/p_i. For any subset S of the primes the canonical CRT residue k satisfies

    k/P = frac(sum_{i in S} w_i).

Conversely, the subset selects k=-1 modulo each chosen prime and k=0 modulo every other prime; these are exactly the admissible residues. The zero residue is ignored when finding the least positive start. Since P-1 itself is admissible, a least positive start always lies below P.

Let Q=2^64 and a_i=floor(Q*w_i). All a_i are calculated by exact 128-bit integer division. Let a=sum_{i in S} a_i mod Q, and e=sum_{i in S}(Q*w_i-a_i). Then 0 <= e < r for r>0 (including the empty subset). Taking integer parts yields

    floor(Q*k/P) = (a + floor(e)) mod Q.

If 0 <= k <= K, its scaled integer part is at most U=floor(Q*K/P). Hence a belongs to the circular integer interval [-r,U] modulo Q. The implementation uses this slightly conservative interval, and caps the width at Q-1 if it spans the entire circle. No floating point comparisons are involved.

Split the primes into interleaved groups A,B,H. Gray-code generation enumerates each A and B subset exactly once, retaining its mask; the H groups are enumerated by chunk index. For each chunk and each A key, the eligible B keys lie in a circular interval ending at t=U-base-A.key (mod Q), of width min(Q-1,U+r). The sorted A keys can be split at U-base, so t decreases on each run. A moving predecessor index locates the B keys at or below t. Visiting circular predecessors until the unsigned backward distance exceeds the width enumerates all eligible keys, including duplicates, without enumerating rejected pairs. Each eligible subset is reconstructed exactly using the independently computed prefix-product CRT inverses. The checker rejects any reconstruction that does not match its chosen prime allocation.

The main shared mathematical idea with Claude's solver is the CRT subset decomposition. The arithmetic representation, subset enumeration, prime partition, search predicate, sorting routine and final CRT reconstruction are independently implemented. The filter allows false positives, but the error bound rules out false negatives.

## Tests performed before delivery

- Built on Linux with GCC, C++17, GMP and `-Wall -Wextra -Werror`.
- Brute-force comparison through order 8 with four different partition caps.
- Deliberately incorrect admissible and inadmissible claims.
- Exhaustive full-residue coverage through order 12.
- Synthetic circular-interval tests with duplicate keys, wraparound, zero-width and full-circle intervals, checked against a direct all-pairs enumeration.
- Independent exhaustive minimality checks of Ken's actual data through order 53. The attempted order-54 check did not finish before the execution limit; there is no minimality PASS for orders 54–66 yet.
- Separately checked admissibility, positivity, bit lengths and rounded logarithms for all 66 values with Python exact integer arithmetic (logarithms checked numerically).

See `a118478_verification_1_53.txt` for completed per-order results. The full order-66 check and Mac build remain to be performed on Ken's machine. No claim of formal Lean certification is made.