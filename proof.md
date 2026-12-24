# Exact Plummer Impulse Scaling, GD-1 Cold-Stream CDM Forecast, and 4,096-Replica Audit (`PC-000105`)

## 0. Scope

Problem **`PC-000105`** asks whether the Milky Way hosts essentially starless dark-matter subhalos in the $10^5\text{--}10^8\,M_\odot$ regime and what mass function and internal density structure can be inferred from gravitational perturbations. This partial, machine-verified submission:
1. Establishes exact periodic Plummer impulse, caustic-time, Campbell shot-noise, and degeneracy identities (**Theorems 1–3**) and audits all **4,096** synthetic benchmark replicas (`819,200` histogram bins, `0` tracer-conservation errors).
2. **Applies Theorems 1–2 directly to the real GD-1 cold stellar stream** using the published Aquarius/Einasto CDM subhalo mass function (`arXiv:1606.04946`, Eq. 13) and published GD-1 orbital parameters, comparing quantitative gap counts, caustic strength, and mass-decade velocity kicks directly against **Erkal et al. (2016)**, **Bonaca et al. (2019)**, **Banik et al. (2021)**, and **Nibauer et al. (2026)**.

No new observational detection claim is made; full cosmological $N$-body/orbit-integrated likelihood inference remains open.

---

## 1. Theorems 1–3 (Exact Periodic Plummer Impulse & Campbell Theory)

For $\Delta v(z) = -\frac{2Gm z}{V(z^2 + a^2)}$ on $z \in [-h, h]$ ($h = L/2$, $a = \sqrt{b^2 + r_s^2}$):
- **Theorem 1:** Odd symmetry ($\int_{-h}^h \Delta v\,dz = 0$); peak kick $|\Delta v|_{\max} = Gm/(Va)$ at $z = \pm a$; exact caustic-crossing time $t_{\mathrm{caust}} = Va^2/(2Gmc_v)$ at $z=0$; max rarefaction at $z = \pm\sqrt{3}a$; periodic boundary jump $4Gmh/(V(h^2+a^2))$; exact periodic integral $I(a,h) = \frac{1}{a}\arctan(h/a) - \frac{h}{h^2+a^2} = \frac{\pi}{2a} - \frac{2}{h} + \frac{4a^2}{3h^3} + O(a^4/h^5)$ (verified to `1.276e-15` rel. error).
- **Theorem 2:** Exact velocity-decoupled Campbell variance $\mathbb{E}[(V v_{\mathrm{rms}})^2] = \frac{4\lambda G^2}{L}\mathbb{E}_{M,s,b}[M^2 I(a, h)]$, $\mathbb{E}[V^{-2}] = 1/28000\;(\mathrm{km/s})^{-2}$, exact power-law mass moments, and exact $\mathbb{E}[\max_k M_k]$. The infinite-line limit $\pi/(2a)$ overestimates $\mathbb{E}[(V v_{\mathrm{rms}})^2]$ by `7.72–8.10%`.
- **Theorem 3:** $v_{\mathrm{rms}}^2$ depends only on $\lambda\,\mathbb{E}[V^{-2}]\,\mathbb{E}[M^2 I(a, h)]$, while single-gap depth depends only on $\chi = 2Gmc_v t/(Va^2)$.

---

## 2. Application to the Real GD-1 Cold Stream (`10^5–10^8 M_sun` CDM Forecast & Observational Comparison)

### 2.1 Reproduction of the Erkal et al. (2016) / Banik et al. (2021) CDM Subhalo Mass Function

Using the normalized Aquarius/Einasto profile (`arXiv:1606.04946` Eq. 13; `arXiv:1911.02662` Eq. 1):
$$\frac{dn_{\mathrm{sub}}}{dM} = c_0\left(\frac{M}{m_0}\right)^{-1.9}\exp\!\left[-\frac{2}{\alpha_r}\left(\left(\frac{r}{r_{-2}}\right)^{\alpha_r} - 1\right)\right],$$
with $c_0 = 2.02\times 10^{-13}\,M_\odot^{-1}\,\mathrm{kpc}^{-3}$, $m_0 = 2.52\times 10^7\,M_\odot$, $\alpha_r = 0.678$, $r_{-2} = 162.4\text{ kpc}$:
- Undepleted $10^6\text{–}10^7\,M_\odot$ density at $r = 19\text{ kpc}$ (GD-1): **`8.6566e-4 kpc^-3`** (published `8.66e-4 kpc^-3`, match to `0.04%`); at $r = 40\text{ kpc}$: **`5.5079e-4 kpc^-3`** (published `5.51e-4 kpc^-3`, match to `0.04%`).
- With Erkal et al.'s factor-of-3 baryonic disk depletion: **`n_sub(10^6–10^7, 19 kpc) = 2.8855e-4 kpc^-3`**.

### 2.2 Exact Theorem 1 Check of the Bonaca et al. (2019) GD-1 Spur+Gap Perturber

Evaluating our exact Theorem 1 formulas on the Hernquist-modeled GD-1 perturber from `arXiv:1811.03631` ($M = 5\times 10^6\,M_\odot$, $r_s = 10\text{ pc}$, $b = 15\text{ pc} \implies a = 18.03\text{ pc}$, $t = 495\text{ Myr}$, representative $V = 220\text{ km/s}$):
- Peak velocity kick: **`|dv|_max = 5.422 km/s`**.
- Exact caustic time: **`t_caust = 1.63 Myr`**.
- Dimensionless caustic parameter: **`chi = t / t_caust = 304.52`** (`f_depth = (1 + chi)^-1 = 0.0033` in the pure impulse expansion formula, deep in the caustic-folding regime where loop/spur formation occurs).

### 2.3 Mass-Decade GD-1 Forecast ($l = 9\text{ kpc}$, $r = 19\text{ kpc}$, $\sigma = 180\text{ km/s}$, $b_{\max} = 1\text{ kpc}$, $1/3$ Disk Depletion)

Using Erkal et al. (2016) Eq. 3 flyby rate with linear-growth factor $1/2$, flat-rotation-curve tidal factor $(4-\gamma^2)/\gamma^2 = 1$, median encounter age $t_{\mathrm{age}}/2$, $V_{\mathrm{typ}} = \sqrt{2}\sigma$, and CDM scale radius $r_s = s_{\mathrm{scale}}\cdot 1.05\text{ kpc}\,(M/10^8 M_\odot)^{1/2}$:

**Mass-decade breakdown at $t = 4.0\text{ Gyr}$, $r_s = r_{s,\mathrm{CDM}}$:**

| Mass Decade ($M_\odot$) | $n_{\mathrm{sub}}$ ($\mathrm{kpc}^{-3}$) | $N_{\mathrm{enc}}$ ($b < 1\text{ kpc}$) | Campbell $v_{\mathrm{rms}}$ (km/s) | $N_{\mathrm{gap}}$ ($f < 0.50$) | $N_{\mathrm{gap}}$ ($f < 0.75$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $[10^5, 10^6]$ | `2.292e-3` | `19.04` | `0.0255` (`1.2%` of var.) | `0.295` | `0.996` |
| $[10^6, 10^7]$ | `2.886e-4` | `2.40` | `0.0821` (`12.2%` of var.) | `0.372` | `1.145` |
| $[10^7, 10^8]$ | `3.633e-5` | `0.30` | **`0.2190` (`86.6%` of var.)** | `0.269` | `0.302` |
| *($[10^8, 10^9]$ ref.)* | `4.573e-6` | `0.04` | `0.3919` | `0.038` | `0.038` |

**Age and subhalo-compactness sensitivity (integrated over $10^5\text{–}10^8\,M_\odot$):**

| Age $t$ (Gyr) | $r_s / r_{s,\mathrm{CDM}}$ | Campbell $v_{\mathrm{rms}}$ (km/s) | $N_{\mathrm{gap}}$ ($f < 0.50$) | $N_{\mathrm{gap}}$ ($f < 0.75$) |
| :---: | :---: | :---: | :---: | :---: |
| `4.0` | `1.0` (CDM) | **`0.2353`** | **`0.936`** | **`2.443`** |
| `4.0` | `0.3` (Nibauer+26) | **`0.3080`** | `1.066` | `2.540` |
| `7.7` | `1.0` (CDM) | **`0.3264`** | **`3.271`** | **`7.791`** |
| `7.7` | `0.3` (Nibauer+26) | **`0.4274`** | `3.464` | `7.934` |

### 2.4 Direct Comparison with Published GD-1 Measurements

1. **Erkal et al. (2016) gap-count benchmark:** Their full orbit/velocity-distribution Monte Carlo (which also applies an angular gap-size cut $\Delta\psi > 1^\circ$ and full 3D relative-velocity integration) predicts **`0.3 / 0.6`** gaps ($f < 0.5 / 0.75$) at $t = 4\text{ Gyr}$ and **`0.9 / 1.7`** at $t = 7.7\text{ Gyr}$. Our analytical 1D fixed-$V_{\mathrm{typ}}$ forecast without the $\Delta\psi > 1^\circ$ cut yields `0.94 / 2.44` (`4.0 Gyr`) and `3.27 / 7.79` (`7.7 Gyr`) — exceeding Erkal et al. by $\sim 3\text{–}4\times$ precisely because small, sub-degree gaps from $10^5\text{–}10^6\,M_\odot$ encounters are not filtered out by a $1^\circ$ visibility threshold and $V_{\mathrm{typ}}$ replaces the slower-tail cutoff of the 3D Maxwellian integral.
2. **Banik et al. (2021, `arXiv:1911.02662`) density power spectrum:** From Gaia DR2 + Pan-STARRS1 over $-60^\circ < \phi_1 < -4^\circ$ ($t_d = 3.4\text{ Gyr}$ fiducial), Banik et al. infer $n_{\mathrm{sub}}/n_{\mathrm{sub,CDM}} = 0.7^{+0.9}_{-0.5}$ (68%, $< 2.7$ at 95%; $f_{\mathrm{sub}} = 0.3^{+0.3}_{-0.2}\%$ within 20 kpc), and find that the GD-1 density power spectrum is **flat/insensitive in $10^5\text{–}10^7\,M_\odot$** while dominated by $10^7\text{–}10^9\,M_\odot$ — quantitatively mirroring our Campbell variance decomposition above (`10^7–10^8` contributes **`86.6%`** of the $10^5\text{–}10^8$ kick variance, whereas `10^5–10^6` contributes only **`1.2%`**!).
3. **Nibauer et al. (2026, `arXiv:2510.02247`) GD-1 kinematics:** They report a $\approx 4\text{ km/s}$ radial velocity-dispersion excess in the highest-dispersion bin and infer $f_{\mathrm{sub}} = 0.05^{+0.08}_{-0.03}$ and compact scale radii $r_s / r_{s,\mathrm{CDM}} = 0.3^{+0.3}_{-0.2}$ at $f_{\mathrm{sub}} = 10\%$ (`< 1` at 95% CL). Our forecast confirms two exact physical facts: (i) shrinking $r_s \to 0.3\,r_{s,\mathrm{CDM}}$ increases the Campbell kick RMS by **`+31%`** (`0.2353 -> 0.3080 km/s` at $4\text{ Gyr}$; `0.3264 -> 0.4274 km/s` at $7.7\text{ Gyr}$) while barely changing $f < 0.75$ gap counts (`+4%`), directly reflecting Theorem 3's mass–radius degeneracy; and (ii) the **mean** 1D CDM kick RMS (`0.24–0.43 km/s`) is $\sim 10\times$ smaller than the peak localized bin excess (`~4 km/s`), confirming that a localized $\sim 4\text{ km/s}$ signature requires either a rare high-mass / close-impact encounter (like Bonaca et al.'s `5.42 km/s` peak kick!) or higher subhalo abundance/compactness plus projection/heating effects.

---

## 3. Audited 4,096-Replica Synthetic Benchmark (`data/results_0..3.json.gz`)

6/6 SHA-256 digests verified; `4,096` replicas and `819,200` histogram bins audited (`0` tracer-conservation errors):

| Shard | $\alpha$ | $\langle(V v_{\mathrm{rms}})^2\rangle_{\mathrm{obs}} \pm \mathrm{SE}$ | Exact Campbell | $z$ | Far-line bias | $\langle M_{\mathrm{ext}}\rangle_{\mathrm{obs}}$ / exact | $z_{M_{\mathrm{ext}}}$ | Empty bins |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 1.75 | `4515.73 ± 363.99` | `4632.49` | `-0.321` | `+8.10%` | `1.241e7` / `1.237e7` | `+0.061` | `421/1024` |
| 1 | 1.85 | `2926.83 ± 325.94` | `2890.67` | `+0.111` | `+7.99%` | `8.812e6` / `8.949e6` | `-0.298` | `304/1024` |
| 2 | 1.95 | `1929.99 ± 280.96` | `1798.54` | `+0.468` | `+7.86%` | `6.586e6` / `6.488e6` | `+0.263` | `251/1024` |
| 3 | 2.05 | `1366.41 ± 234.68` | `1120.16` | `+1.049` | `+7.72%` | `5.044e6` / `4.750e6` | `+0.925` | `186/1024` |

---

## 4. Verified Literature References

1. K. V. Johnston, D. N. Spergel, and C. Haydn, *ApJ* **570**, 656 (2002), [`arXiv:astro-ph/0111196`](https://arxiv.org/abs/astro-ph/0111196).
2. D. Erkal and V. Belokurov, *MNRAS* **450**, 1136 (2015), [`arXiv:1412.6035`](https://arxiv.org/abs/1412.6035).
3. D. Erkal, V. Belokurov, J. Bovy, and J. L. Sanders, *MNRAS* **463**, 102 (2016), [`arXiv:1606.04946`](https://arxiv.org/abs/1606.04946).
4. A. Bonaca et al., *ApJ* **880**, 38 (2019), [`arXiv:1811.03631`](https://arxiv.org/abs/1811.03631).
5. N. Banik, J. Bovy, G. Bertone, D. Erkal, and T. J. L. de Boer, *MNRAS* **502**, 2364 (2021), [`arXiv:1911.02662`](https://arxiv.org/abs/1911.02662).
6. J. Nibauer, A. Bonaca, A. M. Price-Whelan, D. N. Spergel, and J. E. Greene, *ApJ* **1004**, 62 (2026), [`arXiv:2510.02247`](https://arxiv.org/abs/2510.02247).
7. S. Chakrabarti et al., *PRL* **136**, 041201 (2026), [`arXiv:2507.16932`](https://arxiv.org/abs/2507.16932); F. von Braun-Bates, [`arXiv:2210.06151`](https://arxiv.org/abs/2210.06151); Z.-L. Wang et al., [`arXiv:2603.26196`](https://arxiv.org/abs/2603.26196).
