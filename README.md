# PC-000105: Exact Plummer Impulse Scaling, GD-1 Cold-Stream CDM Forecast, and 4,096-Replica Audit

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-000105`** (*Low-mass dark matter subhalos in the Milky Way*).

## Summary of Verified Results

1. **Exact Theorems 1–3 & 4,096-replica audit (`819,200` bins):** Exact periodic Plummer impulse geometry, caustic time $t_{\mathrm{caust}} = Va^2/(2Gmc_v)$, exact $I(a,h)$ (`rel_err = 1.276e-15`), exact Campbell variance (`7.72–8.10%` finite-box bias), `0` tracer-conservation errors, all 4 shards within $|z| \le 1.049$.
2. **Real GD-1 cold-stream CDM forecast (`10^5–10^8 M_sun`) vs. published observations:**
   - **Aquarius/Einasto normalization check (`arXiv:1606.04946` Eq. 13):** reproduces `n(10^6–10^7, 19 kpc) = 8.6566e-4` (pub. `8.66e-4`) and `40 kpc = 5.5079e-4` (pub. `5.51e-4`); with $1/3$ disk depletion: `2.8855e-4 kpc^-3`.
   - **Bonaca et al. (2019, `arXiv:1811.03631`) GD-1 perturber:** Theorem 1 yields $|\Delta v|_{\max} = 5.422\text{ km/s}$, $t_{\mathrm{caust}} = 1.63\text{ Myr}$, $\chi = 304.52$ (deep caustic/spur regime).
   - **Mass-decade variance dominance (`4.0 Gyr`, CDM $r_s$):** `10^5–10^6` (`19.04` enc., `v_rms = 0.0255 km/s`, `1.2%` of var.), `10^6–10^7` (`2.40` enc., `0.0821 km/s`, `12.2%`), **`10^7–10^8` (`0.30` enc., `0.2190 km/s`, `86.6%`)** — quantitatively matching Banik et al. (2021, `arXiv:1911.02662`)'s finding that GD-1 power is insensitive to $10^5\text{–}10^7\,M_\odot$.
   - **Gap counts & compactness sensitivity:** `0.94 / 2.44` ($f < 0.50 / 0.75$) at $4.0\text{ Gyr}$ and `3.27 / 7.79` at $7.7\text{ Gyr}$ (vs. Erkal et al.'s `0.3/0.6` and `0.9/1.7` after $\Delta\psi > 1^\circ$ cut); shrinking $r_s \to 0.3\,r_{s,\mathrm{CDM}}$ (Nibauer et al. 2026, `arXiv:2510.02247`) raises mean kick RMS by `+31%` (`0.2353 -> 0.3080 km/s`) while barely shifting gap counts (`+4%`).

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- `check_output.txt` SHA-256: `d5bb0038fc3dd061b52f0bb3156cede5109ab30c563415ed89f2a1a81001b2d7`
- Byte-identical across two consecutive runs; **15/15 fail-closed tamper tests** rejected.
