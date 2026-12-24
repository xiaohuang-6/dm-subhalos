# PC-000105: Exact Impulse-Approximation Scaling, Campbell Shot-Noise Variance, and Degeneracy Audit for Periodic Plummer Subhalo–Stream Encounters

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-000105`** (*Low-mass dark matter subhalos in the Milky Way*).

> **Scope note:** This submission does **not** resolve `PC-000105`. The archived dataset is a synthetic 1D periodic impulse-approximation benchmark (no survey likelihood, no cosmological simulation, no measured Milky Way constraint).

## Summary of Verified Results

1. **Theorem 1 (Single-encounter periodic Plummer impulse geometry & caustic criterion):**
   - Exact peak kick $|\Delta v|_{\max} = G m / (V a)$ at $z = \pm a$, odd symmetry with zero continuum mean momentum kick, maximum compression at $z = 0$ giving exact caustic time $t_{\mathrm{caust}} = V a^2 / (2 G m c_v)$, maximum rarefaction at $z = \pm\sqrt{3}\,a$, and exact periodic boundary jump discontinuity $\frac{4 G m h}{V(h^2 + a^2)}$.
   - Exact periodic mean-square kick integral $I(a, h) = \frac{1}{a}\arctan(h/a) - \frac{h}{h^2 + a^2}$ (verified vs Simpson quadrature to relative error `1.276e-15`), with asymptotic expansion $\frac{\pi}{2a} - \frac{2}{h} + O(a^2/h^3)$ proving why the infinite-line limit overestimates $\mathbb{E}[(V v_{\mathrm{rms}})^2]$ by **7.72–8.10%**.
2. **Theorem 2 (Exact Campbell theorem & extreme-mass distribution):**
   - Exact velocity-decoupled shot-noise variance $\mathbb{E}[(V v_{\mathrm{rms}})^2] = \frac{4\lambda G^2}{L}\mathbb{E}_{M,s,b}[M^2 I(a, h)]$, exact $\mathbb{E}[V^{-2}] = 1/28000\;(\mathrm{km/s})^{-2}$, exact power-law mass moments $\mathbb{E}[M^p]$, and exact expected maximum mass $\mathbb{E}[M_{\mathrm{ext}}]$ for $K \sim \mathrm{Poisson}(15)$.
3. **Theorem 3 (Parameter degeneracy structure):**
   - Shows that $\mathbb{E}[v_{\mathrm{rms}}^2]$ constrains only the composite product $\lambda\,\mathbb{E}[V^{-2}]\,\mathbb{E}[M^2 I(a, h)]$, while single-encounter gap depth depends only on $\chi = 2 G m c_v t / (V a^2)$, explaining the slope–rate–concentration degeneracy.
4. **Full audit of 4,096 synthetic replicas (`results_0.json.gz`–`results_3.json.gz`):**
   - Verified SHA-256 digests and byte sizes for all 6 compressed artifacts in `data/manifest.json`.
   - Checked **4,096 replicas** and **819,200 histogram bins** (0 tracer-conservation errors, 0 bound/finiteness errors).
   - Every shard ($\alpha \in \{1.75, 1.85, 1.95, 2.05\}$) agrees with Theorem 2's exact Campbell prediction ($z \in [-0.321, +1.049]$) and extreme-mass expectation ($z \in [-0.298, +0.925]$).

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `072f340aa9f6d7d19785ffce0c0be643065380dd4096df131604a669c51d0a11`

## Repository Contents

- `proof.md` — complete derivations (Theorems 1–3), full 4-shard audit table, scope limits, and verified literature references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
