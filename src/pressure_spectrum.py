"""
Variable Amplitude Pressure Loading — NNpHSCC context.

Per-cycle crack growth: HEDE component of Xing's model, Eqs. (6)-(7) of
Sun, Zhou & Kang (2021), doi:10.1186/s43065-021-00042-1:

  A      = 4 (1 + nu) Omega / (3 pi k_B T sqrt(2 pi) ln(1/c0))
  da/dN  = A^2 (1+R)/(1-R) dK^2 / (f/f_crit)^gamma          f >  f_crit
  da/dN  = A^2 (1+R)/(1-R) dK^2                             f <= f_crit
  f_crit = (1+nu) Omega D (K_max + K_min) (r_p^-0.5 - R_eq^-0.5)
           / (pi (R_eq - r_p)^2 k_B T 3 sqrt(2 pi))
  r_p    = (K_max/sigma_y)^2 / (6 pi),   R_eq = r_p + 0.13 mm

SI units inside (K in Pa m^0.5, da/dN in m).

Pressure spectrum types [SOURCE: Chen literature, ScienceDirect Topics Ch.30]:
  Type I  — underload (downstream compressor, within 30 km)
  Type II — mean-load fluctuation (mid-pipeline)
  Type III — mixed random

Underload interaction: minor cycles are multiplied by F_INT = 10 [ASSUMED,
Chen 2007 via a secondary source]. The measured rates used to check the law
are constant-amplitude periods and do not test it.
"""
import numpy as np
from src.constants import (
    P_OP_BAR, P_CYCLE_FRAC_MAJOR, P_CYCLE_FRAC_MINOR,
    FREQ_MAJOR_HZ, FREQ_MINOR_HZ, F_INT_UNDERLOAD,
    R_RATIO_MAJOR, R_RATIO_MINOR, N_MINOR_PER_MAJOR, K_TH_AIR,
    STEEL_SMYS, STEEL_NU, XING_D, XING_OMEGA, XING_C0, XING_GAMMA,
    XING_R_SUPPLY, XING_T_K, K_BOLTZMANN,
)
SEC_PER_YR = 365.25 * 24 * 3600


class PressureSpectrum:
    """Operational pressure spectrum for NNpHSCC crack growth calculation."""

    def __init__(self, spectrum_type="Type_I",
                 P_max_bar=P_OP_BAR,
                 frac_major=P_CYCLE_FRAC_MAJOR,
                 frac_minor=P_CYCLE_FRAC_MINOR,
                 f_major_Hz=FREQ_MAJOR_HZ,
                 f_minor_Hz=FREQ_MINOR_HZ,
                 n_minor_per_major=N_MINOR_PER_MAJOR):
        """
        Parameters
        ----------
        spectrum_type : str — 'Type_I' (underload), 'Type_II' (CA), 'Type_III' (mixed)
        P_max_bar     : float — maximum operating pressure [bar]
        frac_major    : float — ΔP/P_max for major underload cycle [ASSUMED]
        frac_minor    : float — ΔP/P_max for minor ripple cycles [ASSUMED]
        f_major_Hz    : float — frequency of major cycles [Hz]
        f_minor_Hz    : float — frequency of minor cycles [Hz]
        n_minor_per_major : int — number of minor cycles between underloads
        """
        self.type = spectrum_type
        self.P_max = P_max_bar
        self.frac_major = frac_major
        self.frac_minor = frac_minor
        self.f_major = f_major_Hz
        self.f_minor = f_minor_Hz
        self.n_minor = n_minor_per_major

    def dP_major(self):
        return self.P_max * self.frac_major

    def dP_minor(self):
        return self.P_max * self.frac_minor

    def R_major(self):
        return R_RATIO_MAJOR

    def R_minor(self):
        return R_RATIO_MINOR

    def describe(self):
        return (f"{self.type}: ΔP_major={self.dP_major():.1f} bar "
                f"@ {self.f_major*86400:.1f} cycles/day | "
                f"ΔP_minor={self.dP_minor():.1f} bar × {self.n_minor} ripples/major")


def f_crit(K_max_MPa, delta_K_MPa, sigma_y_MPa=STEEL_SMYS * 1e-6,
           D=XING_D, omega=XING_OMEGA, T=XING_T_K):
    """Frequency [Hz] below which the rate no longer depends on frequency, Eq. (7)."""
    r_p = (K_max_MPa / sigma_y_MPa) ** 2 / (6.0 * np.pi)
    R_eq = r_p + XING_R_SUPPLY
    K_sum = (2.0 * K_max_MPa - delta_K_MPa) * 1e6           # K_max + K_min [Pa m^0.5]
    return ((1.0 + STEEL_NU) * omega * D * K_sum * (r_p ** -0.5 - R_eq ** -0.5)
            / (np.pi * (R_eq - r_p) ** 2 * K_BOLTZMANN * T * 3.0 * np.sqrt(2.0 * np.pi)))


def da_dN_Xing_HEDE(K_max_MPa, delta_K_MPa, f_Hz, c0=XING_C0,
                    sigma_y_MPa=STEEL_SMYS * 1e-6, D=XING_D, omega=XING_OMEGA,
                    T=XING_T_K, microstructure_factor=1.0, model_error=1.0):
    """
    da/dN [m/cycle], HEDE component of Xing's model, Eq. (6).

    c0 is the atomic H/Fe ratio away from the crack tip. model_error multiplies
    the rate (observed/predicted). Below K_TH_AIR nothing grows [ASSUMED, not
    part of the published equation].
    """
    if delta_K_MPa <= 0 or K_max_MPa <= K_TH_AIR:
        return 0.0
    A = (4.0 * (1.0 + STEEL_NU) * omega
         / (3.0 * np.pi * K_BOLTZMANN * T * np.sqrt(2.0 * np.pi) * np.log(1.0 / c0)))
    # (1+R)/(1-R) dK^2 = (K_max + K_min) dK
    da_dN = A ** 2 * (2.0 * K_max_MPa - delta_K_MPa) * delta_K_MPa * 1e12
    fc = f_crit(K_max_MPa, delta_K_MPa, sigma_y_MPa, D, omega, T)
    if f_Hz > fc:
        da_dN /= (f_Hz / fc) ** XING_GAMMA
    da_dN *= microstructure_factor * model_error
    return float(np.clip(da_dN, 0.0, 1e-3))  # max 1mm/cycle physical cap


def da_dt_variable_amplitude(a_m, spectrum: PressureSpectrum,
                               K_I_func,            # callable(a, P) → K_I [MPa sqrt(m)]
                               delta_K_func,         # callable(a, P, R) → ΔK
                               microstructure_factor=1.0,
                               model_error=1.0,
                               interaction_factor=F_INT_UNDERLOAD,
                               spectrum_type="Type_I",
                               c0=XING_C0):
    """
    Effective da/dt [m/s] for variable amplitude loading.

    For Type I (underload spectrum) [SOURCE: Chen 2007]:
      da/dt = f_major × da/dN_major + f_minor × da/dN_minor × F_INT

    where F_INT = 10 accounts for the underload cycle activating minor cycles that
    would otherwise be non-propagating (ΔK < ΔK_th in constant amplitude).

    For Type II (constant amplitude, conservative):
      da/dt = f_major × da/dN_major

    For Type III (mixed):
      da/dt = 0.5 × Type_I + 0.5 × Type_II
    """
    P_max = spectrum.P_max

    # Major cycle SIFs
    K_max_maj = K_I_func(a_m, P_max)
    dK_maj    = delta_K_func(a_m, P_max, spectrum.R_major())

    # Minor ripple cycles ride at the peak (same K_max) with a small stress
    # swing governed by R_minor. NOTE: the minor-cycle ΔK is set by R_minor, not
    # by P_CYCLE_FRAC_MINOR — the previous expression algebraically collapsed to
    # P_max, so frac_minor never entered ΔK. Kept behaviour-identical (R_minor).
    K_max_min = K_max_maj
    dK_min    = delta_K_func(a_m, P_max, spectrum.R_minor())

    da_dN_maj = da_dN_Xing_HEDE(K_max_maj, dK_maj, spectrum.f_major, c0=c0,
                                  microstructure_factor=microstructure_factor,
                                  model_error=model_error)
    da_dN_min = da_dN_Xing_HEDE(K_max_min, dK_min, spectrum.f_minor, c0=c0,
                                  microstructure_factor=microstructure_factor,
                                  model_error=model_error)

    if spectrum_type == "Type_I":
        # Underload interaction: minor cycles activated by preceding underload
        da_dt = (spectrum.f_major * da_dN_maj +
                 spectrum.f_minor * da_dN_min * interaction_factor)
    elif spectrum_type == "Type_II":
        da_dt = spectrum.f_major * da_dN_maj
    else:  # Type_III mixed
        da_dt_I  = (spectrum.f_major * da_dN_maj +
                    spectrum.f_minor * da_dN_min * interaction_factor)
        da_dt_II = spectrum.f_major * da_dN_maj
        da_dt = 0.5 * da_dt_I + 0.5 * da_dt_II

    return float(np.clip(da_dt, 0.0, 1e-7))  # max ~3 m/yr physical cap
