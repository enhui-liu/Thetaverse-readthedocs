# ThetaVerse performance scaling

Measured 2026-09-28T13:00:58+00:00 on `Linux-5.14.0-687.17.1.el9_8.x86_64-x86_64-with-glibc2.34` (64 CPUs), seed 7, 5 repetitions (median).

Pipeline: `diversity.core_metrics(shannon, observed, braycurtis) + ordination.pcoa`.

| Samples | Features | Cython (s) | Python (s) | Speedup |
| --- | --- | --- | --- | --- |
| 60 | 300 | 0.028 | 0.028 | 1.01× |
| 120 | 600 | 0.021 | 0.022 | 1.05× |
| 240 | 1200 | 0.071 | 0.216 | 3.04× |
| 480 | 2400 | 0.328 | 1.064 | 3.24× |
| 720 | 3600 | 1.032 | 4.191 | 4.06× |
