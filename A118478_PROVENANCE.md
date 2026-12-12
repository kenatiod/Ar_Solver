# A118478 computational provenance (December 2026)

The file [b118478_1_66.txt](b118478_1_66.txt) is a two-column OEIS-style table of orders 1–66, extracted from the original C solver transcript. Orders 1–44 matched the b-file downloaded during that run; orders 45–66 are the extension.

- Computation: [a118478_mitm.c](a118478_mitm.c) (Claude); [notes](a118478_mitm_notes.md); [original run](A118478_run_66.txt), executed by Ken Clements.
- Independent minimality verification: [a118478_verify.cpp](a118478_verify.cpp) (Ken Clements / ChatGPT), using fixed-point interval filtering and exact GMP reconstruction; [documentation](a118478_verify_README.md).
- Independent verification transcripts: [orders 1–53](a118478_verification_1_53.txt) and [orders 54–66](Verifed_66.txt), the latter executed by Ken Clements.
- Archive consistency check: all 66 table entries matched the claimed and reconstructed minima in the PASS rows of the independent logs, with zero smaller positive hits, one claimed witness and one zero residue per order. The later run's chunk counts matched its stated partition.
- Separate witness check: every table entry k was checked using exact arbitrary-precision integer arithmetic for k > 0 and P_r | k(k+1), constructing P_r from the first r primes independently.

[SHA256SUMS](SHA256SUMS) records hashes of the archived solver, verifier, notes, logs, table and this provenance note, as retrieved from the repository or created for this archive. It does not assert byte identity with the original local files (text retrieval may normalize terminal newlines). Historical hashes in the first verification log refer to its original inputs, not necessarily the archived text. On a checkout with unchanged line endings use:

```sh
shasum -a 256 -c SHA256SUMS
# Linux alternative: sha256sum -c SHA256SUMS
```

These are independently reproduced computational minima, not Lean kernel-certified numerical results. Formal certification work is tracked in [PrimeCompleteLean](https://github.com/kenatiod/PrimeCompleteLean/pull/35). No claim of unconditional permanent Wall separation follows from this finite table.
