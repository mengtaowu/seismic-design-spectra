# `seismic-design-spectra`

**Lightweight Earthquake Engineering, Elastodynamic Wave-Mechanics & Wind-Turbine SSI Toolkit**  
*工程抗震规范反应谱、一维层状场地传递矩阵、Ricker 波源边界牵引力与风电塔筒–地基 SSI 模态计算开源工具包*

- **Interactive Web Calculators (Zero-Install Browser Suite)**: **[https://mengtaowu.com/resources.html](https://mengtaowu.com/resources.html)**
- **Author**: **Dr. Mengtao Wu (`吴孟桃`)**, Associate Research Fellow, Department of Civil Engineering and MOE Key Laboratory of Deep Earth Science and Engineering, Sichuan University (`mtwu@scu.edu.cn`)
- **Zero Dependencies**: Pure Python 3 standard library (`math`, `cmath`, `typing`) — drop [`seismic_design_spectra.py`](./seismic_design_spectra.py) into any research script, Jupyter notebook, OpenSeesPy workflow, or SPECFEM3D / ABAQUS preprocessing pipeline.

---

## Key Modules & Physical Formulations | 核心模块与物理算法

| Function | Physical Formulation & Engineering Standard |
| :--- | :--- |
| **`nigam_jennings_spectrum`** | Exact piecewise-linear state-space SDOF response spectrum ($S_a$, $PSV$, $SD$) per **Nigam & Jennings (1969)** with automatic sub-stepping ($T < 25\Delta t$) to eliminate high-frequency numerical artificial damping. |
| **`gb50011_spectrum`** & **`gb50011_tg`** | China **GB 50011-2010 (2016/2024 Ed.)** horizontal seismic influence coefficient $\alpha(T)$ across arbitrary damping ratios $\zeta$ ($\gamma, \eta_1, \eta_2$) and design groups 1–3, including mandatory $+0.05\text{ s}$ characteristic period shift under rare earthquakes (Clause 5.1.4). |
| **`asce7_22_spectrum`** | USA **ASCE/SEI 7-22** design spectral acceleration $S_a(T)$ parameterized by $(S_{DS}, S_{D1}, T_L)$, preserving the $1/T$ velocity-controlled branch and $T > T_L$ ($1/T^2$) displacement-controlled branch. |
| **`eurocode8_spectrum`** | European **EN 1998-1 (Eurocode 8)** Type 1 and Type 2 horizontal elastic response spectra $S_e(T)$ across Ground Types `A`–`E` with damping modifier $\eta = \sqrt{10/(5 + 100\zeta)} \ge 0.55$. |
| **`layered_site_transfer_sh`** | Exact complex **1D viscoelastic Thomson–Haskell SH-wave transfer matrix** (both rock-outcrop $\|H_{\text{out}}(f)\|$ and within-rock $\|H_{\text{in}}(f)\|$ transfer functions), exact $V_{S30}$, NEHRP site class (`A`–`E`), and China **GB 50011 Clauses 4.1.4–4.1.6** overburden depth & equivalent shear-wave velocity ($v_{se}$) classification (`I0`, `I1`, `II`, `III`, `IV`). |
| **`ricker_wavelet_traction`** | Zero-drift analytical **Ricker wavelet** kinematics $(u, v, a)$ in displacement, velocity, or acceleration modes, paired with equivalent absorbing-boundary input traction $\sigma(t) = -2\rho c v(t)$ (kPa) for domain-reduction / viscous-spring artificial boundaries. |
| **`wind_turbine_ssi_modal`** | 20-element Hermitian Euler–Bernoulli tapered steel tower finite-element eigensolver incorporating axial gravity $P\text{–}\Delta$ geometric softening, eccentric RNA rotary inertia, flexible monopile (**Arany et al., 2016**) or circular spread footing (**Gazetas, 1991**) coupled SSI springs, and **DNV-ST-0126** $\pm 10\%$ `1P / 3P` resonance check. |
| **`elastodynamic_moduli`** & **`rayleigh_wave_ratio`** | Exact secular-equation solver for Rayleigh-wave phase velocity ratio $c_R / c_S$, isotropic wave moduli $(G, E, K, \lambda)$, FEM ($\lambda_{\min}/10$) & 4th-order GLL SEM mesh / CFL $\Delta t$ guidelines, 2D/3D viscoelastic artificial boundary springs/dashpots, and two-frequency Rayleigh damping $(\alpha, \beta)$. |

---

## Quick Start | 快速上手

```python
from seismic_design_spectra import (
    gb50011_tg,
    gb50011_spectrum,
    asce7_22_spectrum,
    eurocode8_spectrum,
    nigam_jennings_spectrum,
    layered_site_transfer_sh,
    ricker_wavelet_traction,
    wind_turbine_ssi_modal,
    elastodynamic_moduli,
)

# 1. Multi-code design response spectra (GB 50011 vs. ASCE 7-22 vs. Eurocode 8)
periods = [0.02 * i for i in range(301)]  # 0.00 s to 6.00 s
tg = gb50011_tg(design_group=2, site_class="II", level="basic")  # Tg = 0.40 s
sa_gb = gb50011_spectrum(periods, alpha_max=0.45, tg=tg, zeta=0.05)
sa_asce = asce7_22_spectrum(periods, sds=0.90, sd1=0.48, tl=8.0)
sa_ec8 = eurocode8_spectrum(periods, ag_g=0.25, ground_type="C", spectrum_type=1, zeta=0.05)

# 2. 1D viscoelastic multi-layer SH-wave site transfer & GB 50011 / NEHRP classification
site = layered_site_transfer_sh(
    layers=[
        {"h": 6.0,  "vs": 160.0, "rho": 1850.0, "xi_pct": 4.0},
        {"h": 14.0, "vs": 260.0, "rho": 1950.0, "xi_pct": 3.0},
        {"h": 18.0, "vs": 410.0, "rho": 2050.0, "xi_pct": 2.0},
    ],
    bedrock={"vs": 850.0, "rho": 2400.0, "xi_pct": 1.0},
    freqs_hz=[0.1 * k for k in range(1, 201)],
)
print(site["vs30_ms"], site["nehrp_class"], site["gb50011_class"], site["peak_freq_hz"])

# 3. Ricker wavelet & absorbing-boundary input traction (-2 * rho * c * v) + SDOF spectrum
pulse = ricker_wavelet_traction(fp_hz=2.0, ts_s=1.2, amp=0.35, dt=0.005, kind="acc")
resp = nigam_jennings_spectrum(pulse["a"], dt=0.005, periods=[0.1, 0.3, 0.5, 1.0, 2.0], zeta=0.05)

# 4. Offshore / onshore wind-turbine tower–RNA–SSI modal shift & DNV 1P/3P check
wt = wind_turbine_ssi_modal(hub_height_m=87.6, vs_soil_ms=220.0, foundation="monopile")
print(wt["f1_fixed_hz"], "->", wt["f1_ssi_hz"], wt["dnv_regime"])
```

Run the built-in self-verification directly:

```bash
python3 seismic_design_spectra.py
```

---

## Citation | 学术引用

If this toolkit or the interactive calculators on **[mengtaowu.com](https://mengtaowu.com/resources.html)** assist your research or teaching, please cite our related works on multiscale ground-motion simulation and wind-turbine / urban soil–structure interaction:

```bibtex
@article{wu2022eesd,
  author  = {Wu, Mengtao and Ba, Zhenning and Liang, Jianwen},
  title   = {A workflow multiscale method for 3D broadband ground-motion simulations coupling source, path, and complex site effects},
  journal = {Earthquake Engineering \& Structural Dynamics},
  volume  = {51},
  number  = {12},
  pages   = {2925--2955},
  year    = {2022},
  doi     = {10.1002/eqe.3708}
}

@article{wu2026oe,
  author  = {Wu, Mengtao and Lu, Yugang and Tang, Yanling and Dai, Kaoshan and Ba, Zhenning and Wang, Bin and Li, Tao},
  title   = {Dynamic soil--structure interaction of monopile-supported offshore wind turbines on fluid-saturated seabeds under obliquely incident seismic waves},
  journal = {Ocean Engineering},
  volume  = {373},
  pages   = {129520},
  year    = {2026}
}
```

## License

Released under the [MIT License](./LICENSE).
