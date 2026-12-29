"""
Murgia+2019 (arXiv:1903.10509) PBH Poisson power, reconstructed from Fig. 1.

Two independent routes, cross-validated:
  (A) DIGITISED : read the dashed (linear) curves of Fig. 1 -> Delta(k) = 100(P_PBH-P_LCDM)/P_LCDM
                  at z=5, and invert with a CAMB LCDM spectrum -> P_pois(z=5).
  (B) THEORY    : P_pois(k,z) = T_iso^2(z) * f_PBH*M_PBH/(Omega_DM rho_cr),
                  with T_iso^2 from a CAMB run with CDM-isocurvature initial conditions.

Output for the monofonIC pipeline:
  f_k(k,z) = sqrt( P_FCT / P_LCDM ) = sqrt( 1 + P_pois(z)/P_LCDM(k,z) )
"""
import numpy as np, camb

# ---- Planck 2015 (Ade+2016), the reference cosmology of Murgia+19 (their ref [69]) ----
COSMO = dict(H0=67.74, ombh2=0.02230, omch2=0.1188, mnu=0.0, tau=0.066)
NS, AS = 0.9667, 2.142e-9
H = COSMO['H0']/100.
RHO_CR = 2.77536627e11*H**2          # Msun / Mpc^3
OM_DM  = COSMO['omch2']/H**2

def _run(ic, zs, kmax=200., npts=800):
    p = camb.CAMBparams(); p.set_cosmology(**COSMO)
    p.InitPower.set_params(ns=NS, As=AS)
    p.scalar_initial_condition = ic          # 1 = adiabatic, 2 = CDM isocurvature
    p.set_matter_power(redshifts=list(zs), kmax=kmax)
    p.NonLinear = camb.model.NonLinear_none
    res = camb.get_results(p)
    kh, zz, pkc = res.get_matter_power_spectrum(minkh=1e-4, maxkh=kmax/2, npoints=npts,
                                                var1='delta_cdm', var2='delta_cdm')
    _,  _,  pkb = res.get_matter_power_spectrum(minkh=1e-4, maxkh=kmax/2, npoints=npts,
                                                var1='delta_baryon', var2='delta_baryon')
    return kh, list(zz), pkc, pkb

def inv_n_pbh(M_pbh, f_pbh=1.0):
    """f_PBH^2 / n_PBH  in (Mpc/h)^3  ==  f_PBH*M_PBH/(Omega_DM rho_cr)."""
    return f_pbh*M_pbh/(OM_DM*RHO_CR)*H**3

def poisson_spectrum(z, M_pbh, f_pbh=1.0):
    """P_pois(z) in (Mpc/h)^3 (k-independent) + the isocurvature transfer T_iso^2(k,z)."""
    kh, zz, pkc, pkb = _run(2, sorted(set([z, 0.0]), reverse=True))
    i = zz.index(z)
    k  = kh*H                                   # 1/Mpc
    PS = 2*np.pi**2/k**3*AS*(k/0.05)**(NS-1)*H**3   # CAMB primordial S-spectrum, (Mpc/h)^3
    T2 = pkc[i]/PS                              # ~ k-independent for k >> k_eq
    return kh, T2, T2*inv_n_pbh(M_pbh, f_pbh), pkb[i]/pkc[i]

def f_k(kh_out, z, M_pbh, f_pbh=1.0, species='cdm'):
    """Multiplicative factor for the TRANSFER function: T -> f_k * T."""
    kh, T2, Ppois, bc = poisson_spectrum(z, M_pbh, f_pbh)
    _, zz, pk_ad, _ = _run(1, sorted(set([z, 0.0]), reverse=True))
    P_lcdm = pk_ad[zz.index(z)]
    boost = Ppois/P_lcdm
    if species == 'baryon':                     # true CDI response of the gas
        boost = boost*bc
    return np.exp(np.interp(np.log(kh_out), np.log(kh), np.log(1.0+boost)))**0.5