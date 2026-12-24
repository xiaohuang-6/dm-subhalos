# Verification Log — PC-000105

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` using deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte sizes in `data/manifest.json`.
- Excluded internal batch-scheduler scripts and job logs from the submission repository.
- Derived Theorem 1 (exact single-encounter periodic Plummer impulse geometry, peak kick, caustic time, rarefaction maximum, boundary jump discontinuity, exact periodic integral `I(a, h)`, and finite-box asymptotic correction), Theorem 2 (exact Campbell theorem for Poisson flyby shot-noise variance `E[(V*v_rms)^2]`, exact `E[V^-2]`, truncated power-law mass moments, and exact extreme-mass expectation `E[M_ext]`), and Theorem 3 (exact parameter degeneracy structure).
- Resolved an initial midpoint-quadrature discrepancy in the impact-parameter integral by substituting `b = r_s * sinh(t)` to remove the `1/a` peak smoothly, bringing all four shards into exact agreement (`|z| <= 1.049`).
- Verified all 5 literature citations against published records (exact titles, authors, venues, and arXiv IDs).
- Built pure-stdlib Python 3 verifier `verify.py` (compatible with Python 3.6+) auditing all 4,096 replicas and 819,200 histogram bins with 0 tracer-conservation errors and 12/12 fail-closed tamper tests rejected.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256: `072f340aa9f6d7d19785ffce0c0be643065380dd4096df131604a669c51d0a11`).

## Revision 2 Update (2026-12-24)
- Applied Theorems 1-2 to GD-1 with Aquarius/Einasto CDM subhalo mass function (10^5-10^8 M_sun), reproduced Erkal et al. (2016) densities, evaluated Bonaca et al. (2019) perturber, and compared gap counts and Campbell v_rms against Banik et al. (2021) and Nibauer et al. (2026). verify.sh byte-identical twice, 15/15 tamper tests rejected, check_output.txt SHA-256 d5bb0038fc3dd061b52f0bb3156cede5109ab30c563415ed89f2a1a81001b2d7.
