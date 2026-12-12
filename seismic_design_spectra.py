<div align="center">

# `wind-turbine-ssi-impedance`

**Handbook & Design-Code Foundation Impedance, Monopile SSI Frequency Shift & DNV 1P/3P Calculator**  
*基于国际公开规范与经典手册公式的风电基础动力阻抗、单桩 SSI 自振频率折减与 1P/3P 共振校核速算工具*

**[Academic Homepage (`mengtaowu.com`)](https://mengtaowu.com)** · **[Interactive Web Suite](https://mengtaowu.com/resources.html)** · **[Single-File Python Script (`wind_turbine_ssi_impedance.py`)](./wind_turbine_ssi_impedance.py)**

</div>

<p align="center">
  <img src="./wind-turbine-ssi-campbell-sweep.gif" alt="NREL 5-MW hub dynamic amplification and SSI natural frequency shift across soil shear-wave velocities relative to DNV 1P and 3P operational bands" width="98%" />
</p>

<p align="center">
  <img src="./wind-turbine-ssi-impedance-overview.png" alt="Public handbook & code evaluations: (a) Gazetas (1991) dynamic impedance coefficients, (b) NREL 5-MW monopile SSI frequency curve, (c) DNV-ST-0126 Campbell diagram" width="98%" /><br/>
  <sub><b>Public design-handbook formulations:</b> <b>(a)</b> Gazetas (1991) circular foundation dynamic stiffness &amp; radiation-damping coefficients vs. <i>a</i><sub>0</sub> = &omega;<i>R</i>/<i>V<sub>S</sub></i>; <b>(b)</b> Public NREL 5-MW tapered tower fundamental frequency reduction vs. soil <i>V<sub>S</sub></i> (Arany et al., 2017); <b>(c)</b> DNV-ST-0126 Campbell 1P / 3P resonance avoidance check.</sub>
</p>

---

## Scope & Public Formulations | 工具定位与公开规范公式

This zero-dependency Python utility packages **standard public handbook and international design-code equations** for preliminary wind-turbine support-structure modal sizing and classroom teaching:

1. **Slender Monopile Coupled Mudline Stiffness (`monopile_stiffness_arany`)**:  
   Closed-form lateral ($K_L$), rocking ($K_R$), and cross-coupling ($K_{LR}$) pile-head springs per **Arany et al. (2017)** and **Randolph (1981)**.
2. **Frequency-Dependent Foundation Impedance (`gazetas_circular_impedance`)**:  
   Dimensionless dynamic stiffness $k(a_0)$ and geometric radiation damping $c(a_0)$ functions for circular surface/shallow foundations per **Gazetas (1991, *Foundation Engineering Handbook*)**.
3. **Public NREL 5-MW Baseline SSI Shift & DNV-ST-0126 Campbell Check (`nrel5mw_ssi_frequency_and_frf`)**:  
   Uses the public **NREL/TP-500-38060** 5-MW reference tapered tower & RNA specifications (**Jonkman et al., 2009**) to evaluate flexible-foundation period elongation, hub frequency-response amplification $|H_{\text{hub}}(f)|$, and **DNV-ST-0126** $\pm 10\%$ `1P / 3P` soft–stiff window compliance.

---

## Quick Start | 快速上手

```python
from wind_turbine_ssi_impedance import (
    monopile_stiffness_arany,
    gazetas_circular_impedance,
    nrel5mw_ssi_frequency_and_frf,
)

# 1. Coupled mudline stiffness matrix (K_L, K_LR, K_R) of a 6-m diameter monopile in Vs = 180 m/s soil
mp = monopile_stiffness_arany(vs_soil_ms=180.0, pile_diam_m=6.0, pile_thick_m=0.060, embedment_m=36.0)
print("K_L [N/m], K_R [N*m/rad]:", f"{mp['K_L_N_per_m']:.3e}", f"{mp['K_R_Nm_per_rad']:.3e}")

# 2. Gazetas (1991) frequency-dependent horizontal & rocking impedance coefficients
gaz = gazetas_circular_impedance(freqs_hz=[0.2, 0.5, 1.0, 2.0, 4.0], radius_m=9.0, vs_soil_ms=200.0)
print("Static K_H [GN/m], K_R [GN*m/rad]:", gaz["K_H_static_GN_m"], gaz["K_R_static_GNm_rad"])

# 3. Public NREL 5-MW fixed-base vs. monopile-SSI natural frequency & DNV 1P/3P regime
ssi = nrel5mw_ssi_frequency_and_frf(vs_soil_ms=180.0, pile_diam_m=6.0, embedment_m=36.0)
print(f"f1: {ssi['f1_fixed_hz']:.3f} Hz -> {ssi['f1_ssi_hz']:.3f} Hz ({ssi['frequency_shift_pct']:+.1f}%) | {ssi['dnv_regime']}")
```

Run built-in verification:

```bash
python3 wind_turbine_ssi_impedance.py
```

---

## Further Reading & Related Publications | 延伸阅读与学术交流

For advanced **3D seawater–Biot fluid-saturated seabed–monopile coupled elastodynamics**, **coastal soft-soil oblique seismic wave incidence**, and **near-fault mountainous wind-turbine source–path–site fragility**, please refer to our peer-reviewed studies (academic inquiries welcome via **[mtwu@scu.edu.cn](mailto:mtwu@scu.edu.cn)**):

```bibtex
@article{wu2026oe,
  author  = {Wu, Mengtao and Lu, Yugang and Tang, Yanling and Dai, Kaoshan and Ba, Zhenning and Wang, Bin and Li, Tao},
  title   = {Monopile-supported offshore wind turbine on a saturated seabed: Dynamic behavior across seismic-wave incidence angles},
  journal = {Ocean Engineering},
  volume  = {373},
  pages   = {129520},
  year    = {2026},
  doi     = {10.1016/j.oceaneng.2026.129520}
}

@article{lu2026sdee,
  author  = {Lu, Yugang and Ba, Zhenning and Wu, Mengtao and Li, Tao and Dai, Kaoshan and Wang, J. and Wang, Bin and AlHamaydeh, M.},
  title   = {Dynamic performance evaluation of wind turbines on coastal soft-soil sites subjected to oblique-incident seismic waves},
  journal = {Soil Dynamics and Earthquake Engineering},
  volume  = {209},
  pages   = {110468},
  year    = {2026},
  doi     = {10.1016/j.soildyn.2026.110468}
}

@article{wang2025re,
  author  = {Wang, Wei and Wang, J. and Dai, Kaoshan and Ba, Zhenning and Wu, Mengtao and Zhou, B. and Sharbati, R. and El Damatty, A.},
  title   = {Seismic fragility analysis of near-fault mountainous wind turbines considering source-path-site effects},
  journal = {Renewable Energy},
  volume  = {254},
  pages   = {123706},
  year    = {2025},
  doi     = {10.1016/j.renene.2025.123706}
}
```

**Maintainer**: **[Dr. Mengtao Wu (`吴孟桃`)](https://mengtaowu.com)**, Department of Civil Engineering, Sichuan University, Chengdu 610065, China (`mtwu@scu.edu.cn`).  
Released under the [MIT License](./LICENSE).
