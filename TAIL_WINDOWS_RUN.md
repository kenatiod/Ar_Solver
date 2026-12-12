# Tail-effective x1z window experiment

Ken Clements, December 12, 2026. Transcribed from Ken's reported terminal output.

```text
python3 tail_windows.py b118478_1_66.txt iota_min_hits_40.csv

70 levels with pairs; A118478 data to r = 66

  R best window         (k, C)            B range
 13         0.5      (2, 7.75)   [ -24.1,  -23.5]
 14         2.0      (1.5, 3.0)  [ -11.3,   -9.4]
 15         3.2      (2, 9.75)   [ -43.0,  -39.7]
 16         3.8      (1.75, 6.75)[ -38.3,  -34.5]
 17         3.8      (1.75, 6.75)[ -38.3,  -34.5]
 18         3.8      (1.75, 6.75)[ -38.3,  -34.5]
 19         8.9      (2, 10.0)   [ -45.2,  -36.3]
 20        10.3      (2, 10.0)   [ -45.2,  -34.9]
 21        10.3      (2, 10.0)   [ -45.2,  -34.9]
 22        18.4      (2, 10.0)   [ -50.2,  -31.7]
 23        18.4      (2, 10.0)   [ -50.2,  -31.7]
 24        18.8      (2, 10.0)   [ -50.2,  -31.4]
 25        18.8      (2, 10.0)   [ -50.2,  -31.4]
```

The input hits CSV is not included in this archive. Results are reported,
not independently reproduced here. In particular verify that the CSV level
is the index of the actual greatest prime factor (not a smoothness bound
or another search index); 70 distinct levels in a file named 40 warrants
checking the schema and coverage. The script uses floating point, a finite
grid and a finite closure scan (r < 3000). Rounded endpoints are not
certified inequalities. A positive window is not a proof of the hypothesis.
At R=13 the suggested candidate (2, 7.75, -23.8) is particularly narrow;
power-of-two rounding may consume the available margin. A finer threshold
family or exact rational logarithmic bounds should be investigated before
choosing a production parameter set.
