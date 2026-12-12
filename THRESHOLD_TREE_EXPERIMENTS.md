# Threshold-tree experiments

December 12, 2026. Python prototype by Claude, descending-prime strategy
suggested by ChatGPT, experiments executed by Ken Clements.

Files are preserved as retrieved text. The logs retain the original
historical Path K and Path L labels; these are not certifications of the
current proposed parameter regimes or Lean kernel proofs.

| Log | Orders | Nodes | Candidates | Hits |
|---|---:|---:|---:|---:|
| pathL_tree.log | 20 | 12320728 | 814592 | 0 |
| pathK_tree.log | 19 | 810970 | 79751 | 0 |
| controls.log | 5 | 23347190 | 2664664 | 5 |

The two exclusion runs report zero admissible positive candidates. The five
positive controls used the exact minima from the b-file and recovered one
admissible candidate each. The exclusion runs used floating-point exp
thresholds; exact integer thresholds and certified envelope comparisons
remain necessary. The prototype assumes the stopping modulus exceeds T;
it is not a general verifier for thresholds at or above the full primorial.

Reproduce the exact positive controls from the repository root:

```sh
for r in 20 25 28 30 32; do
  python3 a118478_threshold_tree.py "$r" --exact "$(awk -v r="$r" '$1==r{print $2}' b118478_1_66.txt)"
done
```

See [tail-window results](TAIL_WINDOWS_RUN.md) for the separate empirical
parameter experiment and its limitations. The original SHA256SUMS covers
the earlier exact-minimum archive only; it is not a manifest of these
additional experimental files.
