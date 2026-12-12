"""
seismic_design_spectra — Lightweight Earthquake Engineering, Wave-Mechanics & SSI Toolkit
=========================================================================================

Zero-dependency pure-Python (standard library `math` & `cmath` only; optional NumPy)
reference kernels for earthquake engineering, elastodynamic wave propagation, and
soil–structure interaction (SSI), developed by Dr. Mengtao Wu's Research Group at
Sichuan University (https://mengtaowu.com).

Included Analytical & Numerical Kernels
---------------------------------------
1. `nigam_jennings_spectrum`:
   Exact piecewise-linear state-space SDOF response spectrum (Nigam & Jennings, 1969)
   with automatic sub-stepping for ultra-stiff periods (`T < 25 * dt`).
2. `gb50011_spectrum`, `asce7_22_spectrum`, `eurocode8_spectrum`:
   Multi-code horizontal seismic design response spectra:
   - China GB 50011-2010 (2016/2024 Ed.) including damping correction (gamma, eta1, eta2)
     and rare-earthquake characteristic period shift (+0.05 s);
   - USA ASCE/SEI 7-22 two-period / multi-segment design spectrum with long-period TL;
   - European EN 1998-1 (Eurocode 8) Type 1 / Type 2 elastic response spectrum.
3. `layered_site_transfer_sh`:
   1D viscoelastic multi-layer horizontal shear-wave (SH) Thomson–Haskell transfer
   matrix (outcrop & within-rock transfer functions), exact Vs30, NEHRP site class,
   and China GB 50011 Clause 4.1.4–4.1.6 site classification (I0, I1, II, III, IV).
4. `ricker_wavelet_traction`:
   Zero-drift analytical Ricker wavelet (displacement / velocity / acceleration modes),
   closed-form Fourier amplitude spectrum, and viscous absorbing-boundary traction
   (-2 * rho * c * v) for finite-element / spectral-element wave input.
5. `wind_turbine_ssi_modal`:
   20-element Hermitian Euler–Bernoulli tapered tower + axial P-Delta gravity softening
   + eccentric RNA lumped rotational inertia + flexible monopile (Arany et al., 2017)
   or circular spread footing (Gazetas, 1991) SSI springs & DNV-ST-0126 1P/3P check.
6. `rayleigh_wave_ratio`, `elastodynamic_moduli`, `rayleigh_damping_coeffs`:
   Exact secular-equation root for Rayleigh-wave phase velocity Cr/Cs, isotropic wave
   moduli, FEM/SEM mesh & Courant dt guidelines, 2D/3D viscoelastic artificial boundary
   springs/dashpots, and two-frequency Rayleigh damping (alpha, beta).

Author: Mengtao Wu (mtwu@scu.edu.cn)
Affiliation: Department of Civil Engineering and MOE Key Laboratory of Deep Earth
             Science and Engineering, Sichuan University, Chengdu 610065, China
License: MIT
"""

from __future__ import annotations

import cmath
import math
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

__version__ = "1.0.0"
__author__ = "Mengtao Wu"
__all__ = [
    "G_ACC",
    "nigam_jennings_spectrum",
    "gb50011_tg",
    "gb50011_spectrum",
    "asce7_22_spectrum",
    "eurocode8_spectrum",
    "layered_site_transfer_sh",
    "ricker_wavelet_traction",
    "wind_turbine_ssi_modal",
    "rayleigh_wave_ratio",
    "elastodynamic_moduli",
    "rayleigh_damping_coeffs",
]

G_ACC: float = 9.80665


# ============================================================================
# 1. Exact Nigam-Jennings (1969) Response Spectrum Solver
# ============================================================================
def nigam_jennings_spectrum(
    acc_g: Sequence[float],
    dt: float,
    periods: Sequence[float],
    zeta: float = 0.05,
) -> Dict[str, List[float]]:
    """Compute exact SDOF elastic response spectra (Sa in g, PSV in cm/s, SD in cm)
    using the exact piecewise-linear analytical recurrence of Nigam & Jennings (1969).

    Parameters
    ----------
    acc_g : Sequence[float]
        Ground acceleration time series in units of `g` (1 g = 9.80665 m/s^2).
    dt : float
        Uniform time step in seconds (s).
    periods : Sequence[float]
        Natural vibration periods `T` in seconds (s).
    zeta : float, default 0.05
        Viscous damping ratio (e.g., 0.05 for 5% critical damping).
    """
    if dt <= 0:
        raise ValueError("Time step `dt` must be positive.")
    n = len(acc_g)
    if n < 2:
        raise ValueError("Acceleration series `acc_g` must have at least 2 samples.")

    ag = [float(a) * G_ACC for a in acc_g]
    pga_m = max(abs(x) for x in ag)
    z = min(max(float(zeta), 0.0005), 0.99)
    sqrt_1z2 = math.sqrt(1.0 - z * z)

    sa_g: List[float] = []
    psv_cms: List[float] = []
    sd_cm: List[float] = []

    for T in periods:
        t_val = float(T)
        if t_val <= 1e-4:
            sa_g.append(pga_m / G_ACC)
            psv_cms.append(0.0)
            sd_cm.append(0.0)
            continue

        n_sub = min(40, max(1, math.ceil((25.0 * dt) / t_val))) if t_val < 25.0 * dt else 1
        h = dt / n_sub
        w = (2.0 * math.PI if hasattr(math, "PI") else 2.0 * math.pi) / t_val
        wd = w * sqrt_1z2
        w2 = w * w
        zw = z * w
        exp_term = math.exp(-zw * h)
        sin_wd = math.sin(wd * h)
        cos_wd = math.cos(wd * h)

        a11 = exp_term * ((zw / wd) * sin_wd + cos_wd)
        a12 = (exp_term / wd) * sin_wd
        a21 = -exp_term * (w2 / wd) * sin_wd
        a22 = exp_term * (cos_wd - (zw / wd) * sin_wd)

        k1 = (2.0 * z * z - 1.0) / (w2 * h)
        k3 = 1.0 / w2
        k4 = (2.0 * z) / (w2 * w * h)

        b11 = exp_term * ((k1 + z / w) * (sin_wd / wd) + (k4 + k3) * cos_wd) - k4
        b12 = -exp_term * (k1 * (sin_wd / wd) + k4 * cos_wd) - k3 + k4
        b21 = (
            exp_term * ((k1 + z / w) * (cos_wd - (zw / wd) * sin_wd) - (k4 + k3) * (wd * sin_wd + zw * cos_wd))
            + k3 / h
        )
        b22 = -exp_term * (k1 * (cos_wd - (zw / wd) * sin_wd) - k4 * (wd * sin_wd + zw * cos_wd)) - k3 / h

        u = 0.0
        v = 0.0
        max_u = 0.0
        max_abs_acc = 0.0

        if n_sub == 1:
            for i in range(n - 1):
                a0 = ag[i]
                a1 = ag[i + 1]
                u_next = a11 * u + a12 * v + b11 * a0 + b12 * a1
                v_next = a21 * u + a22 * v + b21 * a0 + b22 * a1
                u, v = u_next, v_next
                if abs(u) > max_u:
                    max_u = abs(u)
                abs_atot = abs(2.0 * zw * v + w2 * u)
                if abs_atot > max_abs_acc:
                    max_abs_acc = abs_atot
        else:
            inv_sub = 1.0 / n_sub
            for i in range(n - 1):
                base_a = ag[i]
                da = (ag[i + 1] - base_a) * inv_sub
                for s in range(n_sub):
                    a0 = base_a + da * s
                    a1 = a0 + da
                    u_next = a11 * u + a12 * v + b11 * a0 + b12 * a1
                    v_next = a21 * u + a22 * v + b21 * a0 + b22 * a1
                    u, v = u_next, v_next
                    if abs(u) > max_u:
                        max_u = abs(u)
                    abs_atot = abs(2.0 * zw * v + w2 * u)
                    if abs_atot > max_abs_acc:
                        max_abs_acc = abs_atot

        sd_cm.append(max_u * 100.0)
        psv_cms.append(max_u * w * 100.0)
        sa_g.append(max_abs_acc / G_ACC)

    return {
        "periods": [float(t) for t in periods],
        "sa_g": sa_g,
        "psv_cms": psv_cms,
        "sd_cm": sd_cm,
    }


# ============================================================================
# 2. Multi-Code Seismic Design Response Spectra (GB 50011, ASCE 7-22, EC8)
# ============================================================================
GB_TG_TABLE: Dict[int, Dict[str, float]] = {
    1: {"I0": 0.20, "I1": 0.25, "II": 0.35, "III": 0.45, "IV": 0.65},
    2: {"I0": 0.25, "I1": 0.30, "II": 0.40, "III": 0.55, "IV": 0.75},
    3: {"I0": 0.30, "I1": 0.35, "II": 0.45, "III": 0.65, "IV": 0.90},
}

GB_ALPHA_MAX_TABLE: Dict[str, Dict[str, float]] = {
    "6_0.05g": {"frequent": 0.04, "basic": 0.12, "rare": 0.28},
    "7_0.10g": {"frequent": 0.08, "basic": 0.23, "rare": 0.50},
    "7_0.15g": {"frequent": 0.12, "basic": 0.34, "rare": 0.72},
    "8_0.20g": {"frequent": 0.16, "basic": 0.45, "rare": 0.90},
    "8_0.30g": {"frequent": 0.24, "basic": 0.68, "rare": 1.20},
    "9_0.40g": {"frequent": 0.32, "basic": 0.90, "rare": 1.40},
}


def gb50011_tg(design_group: int, site_class: str, level: str = "frequent") -> float:
    """Return characteristic period `Tg` (s) per China GB 50011-2010 (2016/2024 Ed.),
    including the mandatory `+0.05 s` shift under rare earthquakes (Clause 5.1.4).
    """
    if design_group not in GB_TG_TABLE:
        raise ValueError("`design_group` must be 1, 2, or 3.")
    sc = site_class.replace("₀", "0").replace("₁", "1")
    if sc not in GB_TG_TABLE[design_group]:
        raise ValueError(f"Unknown GB 50011 `site_class`: {site_class}")
    tg = GB_TG_TABLE[design_group][sc]
    return round(tg + 0.05, 2) if level == "rare" else tg


def gb50011_spectrum(
    periods: Sequence[float],
    alpha_max: float = 0.45,
    tg: float = 0.40,
    zeta: float = 0.05,
) -> List[float]:
    """Evaluate GB 50011-2010 (2016/2024 Ed.) seismic influence coefficient `alpha(T)` (in g)."""
    z = max(0.005, min(float(zeta), 0.30))
    gamma = 0.9 + (0.05 - z) / (0.3 + 6.0 * z)
    eta1 = max(0.0, 0.02 + (0.05 - z) / (4.0 + 32.0 * z))
    eta2 = max(0.55, 1.0 + (0.05 - z) / (0.08 + 1.6 * z))

    out: List[float] = []
    for raw_t in periods:
        T = float(raw_t)
        if T <= 0.0:
            val = 0.45 * alpha_max
        elif T < 0.1:
            val = (0.45 + ((eta2 - 0.45) / 0.1) * T) * alpha_max
        elif T <= tg:
            val = eta2 * alpha_max
        elif T <= 5.0 * tg:
            val = ((tg / T) ** gamma) * eta2 * alpha_max
        else:
            val = max(0.0, (eta2 * (0.2 ** gamma) - eta1 * (T - 5.0 * tg)) * alpha_max)
        out.append(val)
    return out


def asce7_22_spectrum(
    periods: Sequence[float],
    sds: float = 1.0,
    sd1: float = 0.6,
    tl: float = 8.0,
) -> List[float]:
    """Evaluate ASCE/SEI 7-22 design spectral acceleration `Sa(T)` (in g),
    including the long-period transition `TL` (`1/T^2` decay for `T > TL`).
    """
    ts = sd1 / max(sds, 1e-4)
    t0 = 0.2 * ts
    out: List[float] = []
    for raw_t in periods:
        T = float(raw_t)
        if T <= 0.0:
            out.append(0.4 * sds)
        elif T < t0:
            out.append(sds * (0.4 + (0.6 * T) / max(t0, 1e-4)))
        elif T <= ts:
            out.append(sds)
        elif T <= tl:
            out.append(sd1 / T)
        else:
            out.append((sd1 * tl) / (T * T))
    return out


EC8_PARAMS: Dict[int, Dict[str, Tuple[float, float, float, float]]] = {
    1: {
        "A": (1.00, 0.15, 0.40, 2.0),
        "B": (1.20, 0.15, 0.50, 2.0),
        "C": (1.15, 0.20, 0.60, 2.0),
        "D": (1.35, 0.20, 0.80, 2.0),
        "E": (1.40, 0.15, 0.50, 2.0),
    },
    2: {
        "A": (1.00, 0.05, 0.25, 1.2),
        "B": (1.35, 0.05, 0.25, 1.2),
        "C": (1.50, 0.10, 0.25, 1.2),
        "D": (1.80, 0.10, 0.30, 1.2),
        "E": (1.60, 0.05, 0.25, 1.2),
    },
}


def eurocode8_spectrum(
    periods: Sequence[float],
    ag_g: float = 0.25,
    ground_type: str = "C",
    spectrum_type: int = 1,
    zeta: float = 0.05,
) -> List[float]:
    """Evaluate EN 1998-1 (Eurocode 8) horizontal elastic response spectrum `Se(T)` (in g)."""
    gt = ground_type.upper()
    if spectrum_type not in EC8_PARAMS or gt not in EC8_PARAMS[spectrum_type]:
        raise ValueError("Invalid Eurocode 8 `spectrum_type` (1 or 2) or `ground_type` (A-E).")
    s_fac, tb, tc, td = EC8_PARAMS[spectrum_type][gt]
    eta = max(0.55, math.sqrt(10.0 / (5.0 + 100.0 * zeta)))
    out: List[float] = []
    for raw_t in periods:
        T = float(raw_t)
        if T <= 0.0:
            val = ag_g * s_fac
        elif T < tb:
            val = ag_g * s_fac * (1.0 + (T / tb) * (eta * 2.5 - 1.0))
        elif T <= tc:
            val = ag_g * s_fac * eta * 2.5
        elif T <= td:
            val = ag_g * s_fac * eta * 2.5 * (tc / T)
        else:
            val = ag_g * s_fac * eta * 2.5 * ((tc * td) / (T * T))
        out.append(val)
    return out


# ============================================================================
# 3. 1D Viscoelastic Layered SH-Wave Transfer Matrix & Site Classification
# ============================================================================
def layered_site_transfer_sh(
    layers: Sequence[Dict[str, float]],
    bedrock: Dict[str, float],
    freqs_hz: Sequence[float],
) -> Dict[str, object]:
    """Solve 1D horizontally layered viscoelastic SH-wave transfer functions
    (outcrop & within-rock) via the exact complex Thomson–Haskell transfer matrix,
    and determine `Vs30`, `Vse`, NEHRP site class, and China GB 50011 site class.

    Each item in `layers` (from surface downward) is a dict:
        `{"h": thickness_m, "vs": shear_wave_vel_ms, "rho": density_kgm3, "xi_pct": damping_pct}`
    `bedrock` is:
        `{"vs": rock_vs_ms, "rho": rock_density_kgm3, "xi_pct": rock_damping_pct}`
    """
    rock_vs = max(100.0, float(bedrock.get("vs", 800.0)))
    rock_rho = max(1200.0, float(bedrock.get("rho", 2350.0)))
    rock_xi = max(0.001, float(bedrock.get("xi_pct", 1.0)) / 100.0)

    rem30 = 30.0
    tt30 = 0.0
    total_depth = 0.0
    tt_total = 0.0
    for ly in layers:
        h = max(0.1, float(ly["h"]))
        vs = max(30.0, float(ly["vs"]))
        total_depth += h
        tt_total += h / vs
        if rem30 > 0.0:
            dh = min(rem30, h)
            tt30 += dh / vs
            rem30 -= dh
    if rem30 > 0.0:
        tt30 += rem30 / rock_vs
    vs30 = 30.0 / (tt30 or 1.0)

    overburden_end = len(layers)
    if rock_vs >= 500.0:
        while overburden_end > 0 and max(30.0, float(layers[overburden_end - 1]["vs"])) > 500.0:
            overburden_end -= 1
    dz = sum(max(0.1, float(layers[i]["h"])) for i in range(overburden_end))
    d0 = min(dz, 20.0)
    rem20 = d0
    tt20 = 0.0
    for i in range(overburden_end):
        if rem20 <= 0.0:
            break
        dh = min(rem20, max(0.1, float(layers[i]["h"])))
        tt20 += dh / max(30.0, float(layers[i]["vs"]))
        rem20 -= dh
    top_rock_vs = max(30.0, float(layers[overburden_end]["vs"])) if overburden_end < len(layers) else rock_vs
    vse = (d0 / tt20) if d0 > 0.0 else top_rock_vs

    if dz == 0.0:
        gb_class = "I0" if top_rock_vs > 800.0 else "I1"
    elif vse > 500.0:
        gb_class = "I1"
    elif vse > 250.0:
        gb_class = "I1" if dz < 5.0 else "II"
    elif vse > 150.0:
        gb_class = "I1" if dz < 3.0 else ("II" if dz <= 50.0 else "III")
    else:
        gb_class = "I1" if dz < 3.0 else ("II" if dz <= 15.0 else ("III" if dz <= 80.0 else "IV"))

    nehrp = (
        "A" if vs30 > 1500.0 else
        "B" if vs30 > 760.0 else
        "C" if vs30 > 360.0 else
        "D" if vs30 >= 180.0 else "E"
    )

    g_rock = complex(rock_rho * rock_vs * rock_vs, 2.0 * rock_xi * rock_rho * rock_vs * rock_vs)
    vs_rock_star = cmath.sqrt(g_rock / rock_rho)

    h_outcrop: List[float] = []
    h_within: List[float] = []
    peak_amp = 1.0
    peak_freq = 0.0

    for f_raw in freqs_hz:
        f = float(f_raw)
        w = 2.0 * math.pi * f
        u = complex(1.0, 0.0)
        tau = complex(0.0, 0.0)
        for ly in layers:
            h = max(0.1, float(ly["h"]))
            vs = max(30.0, float(ly["vs"]))
            rho = max(1000.0, float(ly.get("rho", 1900.0)))
            xi = max(0.001, float(ly.get("xi_pct", 3.0)) / 100.0)
            g_star = complex(rho * vs * vs, 2.0 * xi * rho * vs * vs)
            vs_star = cmath.sqrt(g_star / rho)
            k_star = w / vs_star if w > 0.0 else complex(0.0, 0.0)
            kh = k_star * h
            cos_kh = cmath.cos(kh)
            sin_kh = cmath.sin(kh)
            imp = g_star * k_star
            if abs(imp) < 1e-18:
                u_next = u
                tau_next = tau
            else:
                u_next = cos_kh * u + (sin_kh / imp) * tau
                tau_next = -imp * sin_kh * u + cos_kh * tau
            u, tau = u_next, tau_next

        h_within.append(1.0 / max(abs(u), 1e-12))
        if w <= 0.0:
            mag_outcrop = 1.0
        else:
            k_rock = w / vs_rock_star
            imp_rock = g_rock * k_rock
            ratio = tau / imp_rock
            two_ainc = u - 1j * ratio
            mag_outcrop = 1.0 / max(abs(two_ainc), 1e-12)
        h_outcrop.append(mag_outcrop)
        if mag_outcrop > peak_amp:
            peak_amp = mag_outcrop
            peak_freq = f

    t0_est = 4.0 * tt_total
    return {
        "vs30_ms": vs30,
        "vse_ms": vse,
        "overburden_depth_m": dz,
        "total_profile_depth_m": total_depth,
        "gb50011_class": gb_class,
        "nehrp_class": nehrp,
        "quarter_wavelength_T0_s": t0_est,
        "quarter_wavelength_f0_hz": (1.0 / t0_est) if t0_est > 0 else 0.0,
        "peak_freq_hz": peak_freq,
        "peak_amplification": peak_amp,
        "freqs_hz": [float(x) for x in freqs_hz],
        "h_outcrop": h_outcrop,
        "h_within": h_within,
    }


# ============================================================================
# 4. Analytical Ricker Wavelet & Absorbing-Boundary Traction (-2*rho*c*v)
# ============================================================================
def ricker_wavelet_traction(
    fp_hz: float = 2.0,
    ts_s: float = 1.5,
    amp: float = 0.01,
    dt: float = 0.005,
    duration_s: float = 4.0,
    kind: str = "disp",
    polarity: int = 1,
    rho_kgm3: float = 2000.0,
    c_wave_ms: float = 300.0,
) -> Dict[str, object]:
    """Generate zero-drift analytical Ricker wavelet kinematics `(u, v, a)` and
    equivalent viscous-boundary input traction `sigma(t) = -2 * rho * c * v(t)` (in kPa).
    """
    fp = max(0.05, float(fp_hz))
    ts = max(0.0, float(ts_s))
    a0 = abs(float(amp))
    sgn = -1.0 if polarity < 0 else 1.0
    n = max(33, int(math.floor(duration_s / dt)) + 1)
    gam = (math.pi * fp) ** 2
    exp0 = math.exp(-gam * ts * ts)

    t_arr: List[float] = []
    u_arr: List[float] = []
    v_arr: List[float] = []
    a_arr: List[float] = []
    tr_kpa: List[float] = []

    for i in range(n):
        ti = i * dt
        tau = ti - ts
        g2 = gam * tau * tau
        ex = math.exp(-g2)
        if kind == "disp":
            ui = sgn * a0 * (1.0 - 2.0 * g2) * ex
            vi = sgn * a0 * 2.0 * gam * tau * (2.0 * g2 - 3.0) * ex
            ai = sgn * a0 * 2.0 * gam * (-4.0 * g2 * g2 + 12.0 * g2 - 3.0) * ex
        elif kind == "vel":
            ui = sgn * a0 * tau * ex
            vi = sgn * a0 * (1.0 - 2.0 * g2) * ex
            ai = sgn * a0 * 2.0 * gam * tau * (2.0 * g2 - 3.0) * ex
        else:
            ai = sgn * a0 * (1.0 - 2.0 * g2) * ex
            vi = sgn * a0 * tau * ex
            ui = (sgn * a0 / (2.0 * gam)) * (exp0 - ex)
        sig = (-2.0 * rho_kgm3 * c_wave_ms * vi) / 1000.0
        t_arr.append(ti)
        u_arr.append(ui)
        v_arr.append(vi)
        a_arr.append(ai)
        tr_kpa.append(sig)

    return {
        "t_s": t_arr,
        "u": u_arr,
        "v": v_arr,
        "a": a_arr,
        "traction_kpa": tr_kpa,
        "f_cutoff_hz": 2.5 * fp,
        "causal_ok": ts >= 1.35 / fp,
    }


# ============================================================================
# 5. Wind-Turbine Tower-RNA-SSI Eigenfrequency & DNV-ST-0126 1P/3P Check
# ============================================================================
def wind_turbine_ssi_modal(
    hub_height_m: float = 87.6,
    d_base_m: float = 6.0,
    t_base_mm: float = 35.1,
    d_top_m: float = 3.87,
    t_top_mm: float = 24.7,
    rna_mass_t: float = 350.0,
    vs_soil_ms: float = 220.0,
    foundation: str = "monopile",
    rpm_min: float = 6.9,
    rpm_max: float = 12.1,
) -> Dict[str, object]:
    """20-element Hermitian Euler–Bernoulli tapered wind-turbine tower FEM solver
    accounting for axial gravity P-Delta softening, eccentric RNA rotary inertia,
    and monopile (Arany et al., 2016) or spread footing (Gazetas, 1991) SSI springs.
    """
    H = max(20.0, float(hub_height_m))
    Db = max(1.5, float(d_base_m))
    tb = max(0.006, float(t_base_mm) / 1000.0)
    Dt = max(1.0, float(d_top_m))
    tt = max(0.005, float(t_top_mm) / 1000.0)
    m_rna = max(5000.0, float(rna_mass_t) * 1000.0)
    Es = 210e9
    rho_eff = 8500.0

    ne = 20
    ndof = 2 * (ne + 1)
    le = H / ne
    elem_i: List[float] = []
    elem_ml: List[float] = []
    tower_mass = 0.0

    for e in range(ne):
        s = (e + 0.5) / ne
        d_cur = Db + (Dt - Db) * s
        t_cur = min(0.42 * d_cur, tb + (tt - tb) * s)
        di = d_cur - 2.0 * t_cur
        area = (math.pi / 4.0) * (d_cur * d_cur - di * di)
        elem_i.append((math.pi / 64.0) * (d_cur ** 4 - di ** 4))
        elem_ml.append(rho_eff * area)
        tower_mass += rho_eff * area * le

    elem_p = [0.0] * ne
    cum_above = m_rna * G_ACC
    for e in range(ne - 1, -1, -1):
        w_elem = elem_ml[e] * le * G_ACC
        elem_p[e] = cum_above + 0.5 * w_elem
        cum_above += w_elem

    def _solve_linear(a_mat: List[List[float]], b_vec: List[float]) -> List[float]:
        m = len(b_vec)
        A = [row[:] for row in a_mat]
        b = b_vec[:]
        for k in range(m):
            piv = max(range(k, m), key=lambda i: abs(A[i][k]))
            if piv != k:
                A[k], A[piv] = A[piv], A[k]
                b[k], b[piv] = b[piv], b[k]
            akk = A[k][k] or 1e-18
            for i in range(k + 1, m):
                fac = A[i][k] / akk
                for j in range(k + 1, m):
                    A[i][j] -= fac * A[k][j]
                b[i] -= fac * b[k]
        x = [0.0] * m
        for i in range(m - 1, -1, -1):
            s_val = b[i] - sum(A[i][j] * x[j] for j in range(i + 1, m))
            x[i] = s_val / (A[i][i] or 1e-18)
        return x

    def _run_modal(springs: Optional[Dict[str, float]]) -> Tuple[float, float]:
        K = [[0.0] * ndof for _ in range(ndof)]
        M = [[0.0] * ndof for _ in range(ndof)]
        L, L2, L3 = le, le * le, le ** 3
        for e in range(ne):
            cE = (Es * elem_i[e]) / L3
            cG = elem_p[e] / (30.0 * L)
            cM = (elem_ml[e] * L) / 420.0
            ke = [
                [12 * cE - 36 * cG, 6 * L * cE - 3 * L * cG, -12 * cE + 36 * cG, 6 * L * cE - 3 * L * cG],
                [6 * L * cE - 3 * L * cG, 4 * L2 * cE - 4 * L2 * cG, -6 * L * cE + 3 * L * cG, 2 * L2 * cE + L2 * cG],
                [-12 * cE + 36 * cG, -6 * L * cE + 3 * L * cG, 12 * cE - 36 * cG, -6 * L * cE + 3 * L * cG],
                [6 * L * cE - 3 * L * cG, 2 * L2 * cE + L2 * cG, -6 * L * cE + 3 * L * cG, 4 * L2 * cE - 4 * L2 * cG],
            ]
            me = [
                [156 * cM, 22 * L * cM, 54 * cM, -13 * L * cM],
                [22 * L * cM, 4 * L2 * cM, 13 * L * cM, -3 * L2 * cM],
                [54 * cM, 13 * L * cM, 156 * cM, -22 * L * cM],
                [-13 * L * cM, -3 * L2 * cM, -22 * L * cM, 4 * L2 * cM],
            ]
            idx = 2 * e
            for r in range(4):
                for c in range(4):
                    K[idx + r][idx + c] += ke[r][c]
                    M[idx + r][idx + c] += me[r][c]

        tw, tth = 2 * ne, 2 * ne + 1
        e_hub = 1.9
        M[tw][tw] += m_rna
        M[tw][tth] += m_rna * e_hub
        M[tth][tw] += m_rna * e_hub
        M[tth][tth] += m_rna * (e_hub * e_hub + 4.0)

        if springs is None:
            act = list(range(2, ndof))
        else:
            K[0][0] += springs["KL"]
            K[1][1] += springs["KR"]
            K[0][1] += springs.get("KLR", 0.0)
            K[1][0] += springs.get("KLR", 0.0)
            M[0][0] += tower_mass * 0.05
            M[1][1] += tower_mass * 0.05
            act = list(range(ndof))

        m = len(act)
        Ka = [[K[act[r]][act[c]] for c in range(m)] for r in range(m)]
        Ma = [[M[act[r]][act[c]] for c in range(m)] for r in range(m)]

        def _mv(mat: List[List[float]], vec: List[float]) -> List[float]:
            return [sum(mat[r][c] * vec[c] for c in range(m)) for r in range(m)]

        def _dot(u: List[float], v: List[float]) -> float:
            return sum(u[i] * v[i] for i in range(m))

        v1 = [((i + 1) / m) if i % 2 == 0 else 0.0 for i in range(m)]
        w2_1 = 1.0
        for _ in range(16):
            y = _solve_linear(Ka, _mv(Ma, v1))
            nrm = math.sqrt(max(1e-30, _dot(y, _mv(Ma, y))))
            v1 = [y[i] / nrm for i in range(m)]
            w2_1 = _dot(v1, _mv(Ka, v1))

        v2 = [math.sin(math.pi * (i + 1) / m) if i % 2 == 0 else 0.0 for i in range(m)]
        w2_2 = 1.0
        for _ in range(20):
            p1 = _dot(v2, _mv(Ma, v1))
            v2 = [v2[i] - p1 * v1[i] for i in range(m)]
            y = _solve_linear(Ka, _mv(Ma, v2))
            p2 = _dot(y, _mv(Ma, v1))
            y = [y[i] - p2 * v1[i] for i in range(m)]
            nrm = math.sqrt(max(1e-30, _dot(y, _mv(Ma, y))))
            v2 = [y[i] / nrm for i in range(m)]
            w2_2 = _dot(v2, _mv(Ka, v2))

        return math.sqrt(max(0.0, w2_1)) / (2.0 * math.pi), math.sqrt(max(0.0, w2_2)) / (2.0 * math.pi)

    f1_fb, f2_fb = _run_modal(None)
    vs = max(60.0, float(vs_soil_ms))
    gs = 1950.0 * vs * vs
    nu_s = 0.35
    e_soil = 2.0 * gs * (1.0 + nu_s)

    if foundation == "fixed":
        f1_ssi, f2_ssi = f1_fb, f2_fb
    elif foundation == "footing":
        rf = 1.55 * Db
        f1_ssi, f2_ssi = _run_modal({
            "KL": (8.0 * gs * rf) / (2.0 - nu_s),
            "KR": (8.0 * gs * (rf ** 3)) / (3.0 * (1.0 - nu_s)),
            "KLR": 0.0,
        })
    else:
        dp = Db
        tp = max(0.045, 1.6 * tb)
        ip = (math.pi / 64.0) * (dp ** 4 - (dp - 2.0 * tp) ** 4)
        ep_eq = (Es * ip) / ((math.pi / 64.0) * (dp ** 4))
        f1_ssi, f2_ssi = _run_modal({
            "KL": 1.06 * e_soil * dp * ((ep_eq / e_soil) ** 0.21),
            "KR": 0.15 * e_soil * (dp ** 3) * ((ep_eq / e_soil) ** 0.75),
            "KLR": -0.22 * e_soil * (dp ** 2) * ((ep_eq / e_soil) ** 0.50),
        })

    f1p_min, f1p_max = rpm_min / 60.0, rpm_max / 60.0
    f3p_min, f3p_max = 3.0 * rpm_min / 60.0, 3.0 * rpm_max / 60.0
    if f1_ssi < 0.9 * f1p_min:
        regime, safe = "soft-soft", True
    elif f1_ssi <= 1.1 * f1p_max:
        regime, safe = "1P-resonance", False
    elif f1_ssi < 0.9 * f3p_min:
        regime, safe = "soft-stiff", True
    elif f1_ssi <= 1.1 * f3p_max:
        regime, safe = "3P-resonance", False
    else:
        regime, safe = "stiff-stiff", True

    return {
        "tower_mass_t": tower_mass / 1000.0,
        "f1_fixed_hz": f1_fb,
        "f2_fixed_hz": f2_fb,
        "f1_ssi_hz": f1_ssi,
        "f2_ssi_hz": f2_ssi,
        "ssi_frequency_shift_pct": (f1_ssi / f1_fb - 1.0) * 100.0,
        "f_1p_band_hz": (f1p_min, f1p_max),
        "f_3p_band_hz": (f3p_min, f3p_max),
        "dnv_regime": regime,
        "dnv_10pct_safe": safe,
    }


# ============================================================================
# 6. Elastodynamic Wave Moduli, Exact Rayleigh Speed & Artificial Boundary
# ============================================================================
def rayleigh_wave_ratio(nu: float) -> float:
    """Solve the exact Rayleigh-wave secular equation for `Cr / Cs` given Poisson's ratio `nu`."""
    v = max(-0.95, min(0.4999, float(nu)))
    alpha2 = (1.0 - 2.0 * v) / (2.0 * (1.0 - v))

    def _f(xi: float) -> float:
        return (2.0 - xi) ** 2 - 4.0 * math.sqrt(max(0.0, 1.0 - alpha2 * xi)) * math.sqrt(max(0.0, 1.0 - xi))

    lo, hi = 0.01, 0.9999999
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if _f(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return math.sqrt(0.5 * (lo + hi))


def elastodynamic_moduli(
    vp_ms: float = 600.0,
    vs_ms: float = 300.0,
    rho_kgm3: float = 2000.0,
    f_max_hz: float = 15.0,
    r_boundary_m: float = 200.0,
    dimension: str = "3d",
) -> Dict[str, float]:
    """Compute isotropic elastodynamic moduli, exact Rayleigh wave speed, FEM/SEM
    element-size & CFL time-step guidelines, and 2D/3D viscoelastic boundary parameters.
    """
    r = max(100.0, float(rho_kgm3))
    vs = max(10.0, float(vs_ms))
    vp = max(vs * math.sqrt(2.0001), float(vp_ms))
    g_mod = r * vs * vs
    m_mod = r * vp * vp
    lam = m_mod - 2.0 * g_mod
    nu = (vp * vp - 2.0 * vs * vs) / (2.0 * (vp * vp - vs * vs))
    e_mod = 2.0 * g_mod * (1.0 + nu)
    k_mod = lam + (2.0 / 3.0) * g_mod
    vr_ratio = rayleigh_wave_ratio(nu)
    vr = vr_ratio * vs
    fm = max(0.1, float(f_max_hz))
    lam_s = vs / fm
    dx_fem = lam_s / 10.0
    dx_sem = 0.8 * lam_s
    rb = max(1.0, float(r_boundary_m))
    alpha_n = 1.0 if dimension.lower() == "2d" else 4.0 / 3.0
    alpha_t = 0.5 if dimension.lower() == "2d" else 2.0 / 3.0
    return {
        "vp_ms": vp,
        "vs_ms": vs,
        "vr_ms": vr,
        "vr_over_vs": vr_ratio,
        "nu": nu,
        "G_GPa": g_mod / 1e9,
        "E_GPa": e_mod / 1e9,
        "K_GPa": k_mod / 1e9,
        "lambda_GPa": lam / 1e9,
        "dx_fem_m": dx_fem,
        "dt_fem_s": (0.45 * dx_fem) / vp,
        "dx_sem_N4_m": dx_sem,
        "dt_sem_N4_s": (0.40 * 0.172673 * dx_sem) / vp,
        "k_boundary_normal_Pam": (alpha_n * g_mod) / rb,
        "k_boundary_tangent_Pam": (alpha_t * g_mod) / rb,
        "c_boundary_normal_Pas_m": r * vp,
        "c_boundary_tangent_Pas_m": r * vs,
    }


def rayleigh_damping_coeffs(xi_pct: float = 2.0, f1_hz: float = 0.8, f2_hz: float = 8.0) -> Dict[str, float]:
    """Compute mass- and stiffness-proportional Rayleigh damping coefficients `(alpha, beta)`
    matching target damping `xi_pct` (%) at control frequencies `f1_hz` and `f2_hz`.
    """
    xi = max(0.0005, min(0.45, float(xi_pct) / 100.0))
    fa = max(0.02, min(float(f1_hz), float(f2_hz)))
    fb = max(fa + 0.05, max(float(f1_hz), float(f2_hz)))
    w1, w2 = 2.0 * math.pi * fa, 2.0 * math.pi * fb
    alpha = (2.0 * xi * w1 * w2) / (w1 + w2)
    beta = (2.0 * xi) / (w1 + w2)
    return {
        "xi": xi,
        "Q_factor": 1.0 / (2.0 * xi),
        "f1_hz": fa,
        "f2_hz": fb,
        "alpha_mass_s_inv": alpha,
        "beta_stiffness_s": beta,
    }


if __name__ == "__main__":
    # Quick self-check demonstration
    periods_demo = [0.0, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0, 6.0]
    gb_sa = gb50011_spectrum(periods_demo, alpha_max=0.45, tg=gb50011_tg(2, "II", "frequent"), zeta=0.05)
    asce_sa = asce7_22_spectrum(periods_demo, sds=1.0, sd1=0.6, tl=8.0)
    ec8_sa = eurocode8_spectrum(periods_demo, ag_g=0.25, ground_type="C", spectrum_type=1)
    print("T (s) :", [round(t, 2) for t in periods_demo])
    print("GB    :", [round(x, 4) for x in gb_sa])
    print("ASCE7 :", [round(x, 4) for x in asce_sa])
    print("EC8   :", [round(x, 4) for x in ec8_sa])

    site_res = layered_site_transfer_sh(
        layers=[
            {"h": 6.0, "vs": 160.0, "rho": 1850.0, "xi_pct": 4.0},
            {"h": 14.0, "vs": 260.0, "rho": 1950.0, "xi_pct": 3.0},
            {"h": 18.0, "vs": 410.0, "rho": 2050.0, "xi_pct": 2.0},
        ],
        bedrock={"vs": 850.0, "rho": 2400.0, "xi_pct": 1.0},
        freqs_hz=[0.2 + 0.1 * k for k in range(100)],
    )
    print(
        f"1D Site: Vs30 = {site_res['vs30_ms']:.1f} m/s ({site_res['nehrp_class']}), "
        f"GB 50011 = {site_res['gb50011_class']}, f_peak = {site_res['peak_freq_hz']:.2f} Hz "
        f"(Amp = {site_res['peak_amplification']:.2f}x)"
    )

    wt_res = wind_turbine_ssi_modal()
    print(
        f"NREL 5MW SSI: f1_fixed = {wt_res['f1_fixed_hz']:.3f} Hz -> "
        f"f1_SSI = {wt_res['f1_ssi_hz']:.3f} Hz ({wt_res['ssi_frequency_shift_pct']:.1f}%), "
        f"regime = {wt_res['dnv_regime']}"
    )
