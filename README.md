<div align="center">

# `seismic-design-spectra`

**Lightweight Earthquake Engineering, 1D Layered Wave-Mechanics & Wind-Turbine SSI Toolkit**  
*工程抗震规范反应谱、一维黏弹性层状场地传递矩阵、Ricker 人工边界牵引力与风电塔筒–单桩 SSI 模态计算开源工具包*

**[Interactive 9-in-1 Web Calculators (`mengtaowu.com/resources.html`)](https://mengtaowu.com/resources.html)** · **[Single-File Python Kernel (`seismic_design_spectra.py`)](./seismic_design_spectra.py)** · **[Citation (`CITATION.cff`)](./CITATION.cff)**

</div>

<p align="center">
  <img src="./seismic-spectra-ssi-demo.gif" alt="Real-time demonstration: Multi-code design spectra, 1D viscoelastic SH wavefield, and offshore monopile wind-turbine SSI" width="98%" />
</p>

<p align="center">
  <img src="./seismic-spectra-ssi-overview.png" alt="Publication-grade benchmark output: (a) GB 50011 vs ASCE 7-22 vs Eurocode 8, (b) 1D SH transfer function, (c) Wind-turbine SSI eigenmodes" width="98%" /><br/>
  <sub><b>Benchmark outputs computed by <code>seismic_design_spectra.py</code>:</b> <b>(a)</b> Multi-code elastic design spectra (GB 50011, ASCE 7-22, Eurocode 8) showing fundamental period elongation <i>T</i><sub>1,SSI</sub>; <b>(b)</b> Exact 1D viscoelastic Thomson–Haskell SH-wave transfer functions (outcrop vs. within-bedrock reference); <b>(c)</b> Offshore 5-MW tapered wind-turbine tower–RNA mode shapes (monopile SSI vs. fixed-base).</sub>
</p>

---

## Highlights | 核心特点

- **Zero External Dependencies (`零第三方依赖`)**: 100% pure Python 3 standard library (`math`, `cmath`, `typing`). Drop [`seismic_design_spectra.py`](./seismic_design_spectra.py) directly into any OpenSeesPy, SPECFEM3D, ABAQUS, MATLAB-Python, or Jupyter workflow.
- **Exact Analytical & State-Space Formulations (`严格解析与状态空间精确积分`)**: Eliminates finite-difference numerical drift and high-frequency artificial damping via exact Nigam–Jennings state transition, complex viscoelastic wave-impedance recursion, and closed-form Rayleigh secular roots.
- **Browser Companion (`零安装在线交互版`)**: Paired 1:1 with the interactive browser calculators at **[mengtaowu.com/resources.html](https://mengtaowu.com/resources.html)**.

---

## Physical Modules | 核心模块与力学列式

| Function | Formulation & Engineering Standard |
| :--- | :--- |
| **`nigam_jennings_spectrum`** | Exact piecewise-linear state-space SDOF response spectrum ($S_a$, $PSV$, $SD$) per **Nigam & Jennings (1969)** with automatic high-frequency sub-stepping ($T < 25\Delta t$). |
| **`gb50011_spectrum`** / **`gb50011_tg`** | China **GB 50011-2010 (2016/2024 Ed.)** seismic influence coefficient $\alpha(T)$ across arbitrary damping ratios $\zeta$ ($\gamma, \eta_1, \eta_2$), design groups 1–3, and $+0.05\text{ s}$ rare-earthquake $T_g$ shift (Clause 5.1.4). |
| **`asce7_22_spectrum`** | USA **ASCE/SEI 7-22** design response spectrum $S_a(T)$ parameterized by $(S_{DS}, S_{D1}, T_L)$, including the long-period $1/T^2$ displacement-controlled branch. |
| **`eurocode8_spectrum`** | European **EN 1998-1 (Eurocode 8)** Type 1 and Type 2 horizontal elastic spectra $S_e(T)$ across Ground Types `A`–`E` with damping correction $\eta = \sqrt{10/(5 + 100\zeta)} \ge 0.55$. |
| **`layered_site_transfer_sh`** | Exact complex **1D viscoelastic Thomson–Haskell SH-wave transfer matrix** (rock-outcrop $\|H_{\text{out}}(f)\|$ and within-bedrock $\|H_{\text{in}}(f)\|$), exact $V_{S30}$, **NEHRP** class (`A`–`E`), and **GB 50011 Clauses 4.1.4–4.1.6** site class (`I0`, `I1`, `II`, `III`, `IV`). |
| **`ricker_wavelet_traction`** | Zero-drift analytical **Ricker wavelet** $(u, v, a)$ in displacement, velocity, or acceleration modes, plus absorbing-boundary equivalent input traction $\sigma(t) = -2\rho c v(t)$ (kPa) for viscous-spring / DRM artificial boundaries. |
| **`wind_turbine_ssi_modal`** | 20-element Hermitian Euler–Bernoulli tapered steel tower FE eigensolver with gravity $P\text{–}\Delta$ geometric softening, eccentric RNA rotary inertia, monopile (**Arany et al., 2017**) or circular footing (**Gazetas, 1991**) coupled SSI springs, and **DNV-ST-0126** $\pm 10\%$ `1P / 3P` check. |
| **`elastodynamic_moduli`** | Exact secular-equation solver for Rayleigh-wave speed $c_R / c_S$, isotropic moduli $(G, E, K, \lambda)$, FEM/SEM element size & CFL $\Delta t$ limits, 2D/3D viscoelastic boundary parameters, and two-frequency Rayleigh damping $(\alpha, \beta)$. |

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
)

# 1. Multi-code design response spectra (GB 50011 vs. ASCE 7-22 vs. Eurocode 8)
periods = [0.02 * i for i in range(201)]  # 0.00 s to 4.00 s
tg = gb50011_tg(design_group=2, site_class="II", level="basic")  # Tg = 0.40 s
sa_gb   = gb50011_spectrum(periods, alpha_max=0.45, tg=tg, zeta=0.05)
sa_asce = asce7_22_spectrum(periods, sds=0.50, sd1=0.25, tl=8.0)
sa_ec8  = eurocode8_spectrum(periods, ag_g=0.20, ground_type="B", spectrum_type=1, zeta=0.05)

# 2. 1D viscoelastic layered SH-wave site transfer & GB 50011 / NEHRP classification
site = layered_site_transfer_sh(
    layers=[
        {"h": 12.0, "vs": 180.0, "rho": 1850.0, "xi_pct": 3.0},
        {"h": 18.0, "vs": 320.0, "rho": 1980.0, "xi_pct": 2.5},
    ],
    bedrock={"vs": 760.0, "rho": 2250.0, "xi_pct": 1.0},
    freqs_hz=[0.05 * k for k in range(1, 301)],
)
print(f"Vs30 = {site['vs30_ms']:.1f} m/s | NEHRP {site['nehrp_class']} | GB {site['gb50011_class']} | f1 = {site['peak_freq_hz']:.2f} Hz")

# 3. Ricker wavelet & viscous-spring boundary traction (-2 * rho * c * v) + Nigam-Jennings spectrum
pulse = ricker_wavelet_traction(fp_hz=2.0, ts_s=1.2, amp=0.35, dt=0.005, kind="acc")
resp  = nigam_jennings_spectrum(pulse["a"], dt=0.005, periods=[0.1, 0.3, 0.5, 1.0, 2.0], zeta=0.05)

# 4. Offshore wind-turbine tower-RNA-monopile SSI modal shift & DNV 1P/3P resonance check
wt = wind_turbine_ssi_modal(hub_height_m=87.6, vs_soil_ms=220.0, foundation="monopile")
print(f"f1 (Fixed -> SSI): {wt['f1_fixed_hz']:.3f} -> {wt['f1_ssi_hz']:.3f} Hz | Regime: {wt['dnv_regime']}")
```

Run built-in verification benchmarks:

```bash
python3 seismic_design_spectra.py
```

---

## Citation & Author | 学术引用与作者

Developed and maintained by **[Dr. Mengtao Wu (`吴孟桃`)](https://mengtaowu.com)**, Associate Research Fellow, Department of Civil Engineering and MOE Key Laboratory of Deep Earth Science and Engineering, Sichuan University (`mtwu@scu.edu.cn`).

```bibtex
@article{wu2022eesd,
  author  = {Wu, Mengtao and Ba, Zhenning and Liang, Jianwen},
  title   = {A procedure for 3D simulation of seismic wave propagation considering source-path-site effects: Theory, verification and application},
  journal = {Earthquake Engineering \& Structural Dynamics},
  volume  = {51},
  number  = {12},
  pages   = {2925--2955},
  year    = {2022},
  doi     = {10.1002/eqe.3708}
}

@article{wu2026oe,
  author  = {Wu, Mengtao and Lu, Yugang and Tang, Yanling and Dai, Kaoshan and Ba, Zhenning and Wang, Bin and Li, Tao},
  title   = {Monopile-supported offshore wind turbine on a saturated seabed: Dynamic behavior across seismic-wave incidence angles},
  journal = {Ocean Engineering},
  volume  = {373},
  pages   = {129520},
  year    = {2026},
  doi     = {10.1016/j.oceaneng.2026.129520}
}
```

Released under the [MIT License](./LICENSE).
