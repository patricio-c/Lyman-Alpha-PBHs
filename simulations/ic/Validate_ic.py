#!/usr/bin/env python3
"""
validate_ic.py
==============
Validate a monofonIC IC by:
  1. Measuring P(k) of total mass, DM-only, and baryons-only via Pylians3,
     EACH ON ITS OWN GRID matching the natural particle resolution
     (so we don't fake-resolve modes beyond each species' k_Nyq).
  2. Overlaying the theoretical P(k) reconstructed from the *input* TF you
     gave to monofonIC (NOT the input_powerspec.txt that monofonIC writes,
     because that one has a different normalization convention).
  3. Overlaying the shot noise floor for each species.
  4. Producing:
       - 1 PNG : 1x3 panel comparison (Total, DM, Baryons) with k_Nyq and shot
                 noise marked on each
       - 1 CSV : measured P(k) of all three species (separate k arrays per species)
       - 1 CSV : histograms of particle masses (DM and baryons)
       - 1 CSV : histograms of particle velocities (vx, vy, vz per species)

All output files include LABEL in their name so you can run this script
for several ICs and stack the .csv files later (FCT, COLIBRE, LCDM, etc).

Grid logic
----------
Each species has a "natural" Nyquist set by its particle count, NOT by the
analysis grid. If you put baryons (N_b = 256^3 in a masked load) on a 512^3
grid, modes between k_Nyq_b and k_Nyq_grid are pure shot noise. We avoid
this by using:
    GRID_DM  = round(N_dm^(1/3))    -> matches DM's natural sampling
    GRID_B   = round(N_b^(1/3))     -> matches baryons' natural sampling
    GRID_TOT = max(GRID_DM, GRID_B) -> finest grid for the joint field
You can override with GRID_OVERRIDE_* below.

Author: built for Pato Colazo's FCT runs.
"""

import numpy as np
import h5py
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import time

import MAS_library as MASL    # Pylians3
import Pk_library as PKL      # Pylians3


# =============================================================================
# USER INPUTS — edit these for your run
# =============================================================================
HDF5_PATH = '/data/contrib/pad_140/pcolazo/IC_lyman_alpha/6_10^6/B80/fct-box-80-1024_ICs_floored.hdf5' #icolazo/lyman/cdm-box-50-376/COLIBRE_ICs_L0050N0376.hdf5'
#HDF5_PATH = '/data/contrib/pad_140/pcolazo/TEST_ICs/mejor_conf/600/sc-20/IC_N0512B020_600_sc.hdf5' #'/home/pcolazo/lyman/cdm-box-50-376/COLIBRE_ICs_L0050N0376.hdf5'
TF_PATH   = 'tf_z/tf_200_v_fct_CLASS.csv' # tf_z/tf_600_v_fct_CLASS.csv'
OUT_DIR   = Path('6_10^6/B80/analise')
LABEL     = 'N1024B080_z200_sc_ICs_floored'         # appended to all output filenames

# Cosmology (must match what you used to make the TF and configure monofonIC)
h     = 0.681
A_s   = 2.0993736148e-09
n_s   = 0.967
k_p   = 0.05      # Mpc^-1, pivot scale of A_s

# Optional blue tilt: set K_T to None to disable, or e.g. 10.0 to enable
K_T   = None      # Mpc^-1 (break scale in physical units, NOT h/Mpc)
N_B   = 2.0       # tilt index above K_T

# Grid resolution per species: set to None to use the natural value from N^(1/3)
GRID_OVERRIDE_DM  = None    # e.g. 512
GRID_OVERRIDE_B   = None    # e.g. 256
GRID_OVERRIDE_TOT = None    # e.g. 512  (defaults to max(DM, B))

MAS        = 'CIC'      # 'NGP', 'CIC', 'TSC', 'PCS'
N_THREADS  = 4

# Histogram bin counts
NBINS_MASS = 80
NBINS_VEL  = 500        # per velocity component
# =============================================================================


OUT_DIR.mkdir(parents=True, exist_ok=True)


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
def natural_grid(n_part):
    """Round N_part^(1/3) to nearest integer; prefer even number for FFTs."""
    g = int(round(n_part ** (1.0 / 3.0)))
    if g % 2 == 1:
        g_lo, g_hi = g - 1, g + 1
        g = g_lo if abs(g_lo**3 - n_part) < abs(g_hi**3 - n_part) else g_hi
    return g


def deposit_mass(pos, mass, BoxSize, Grid, MAS_kind):
    """CIC-deposit mass-weighted particles onto a grid."""
    rho = np.zeros((Grid,) * 3, dtype=np.float32)
    MASL.MA(pos.astype(np.float32), rho, BoxSize, MAS=MAS_kind,
            W=mass.astype(np.float32))
    return rho


def density_to_delta(rho):
    """Normalize a mass-weighted density grid to a delta field."""
    mean_rho = rho.mean()
    if mean_rho <= 0:
        return None
    return (rho / mean_rho - 1.0).astype(np.float32)


def measure_pk(delta, BoxSize, MAS_kind, threads):
    """Wrap Pylians3 P_k call. Returns (k, Pk) in (h/Mpc, (Mpc/h)^3)."""
    pk = PKL.Pk(delta, BoxSize, axis=0, MAS=MAS_kind, threads=threads)
    return pk.k3D, pk.Pk[:, 0]


def shot_noise(BoxSize, N_part):
    """Poisson shot noise level for N particles in a box of volume V."""
    return BoxSize**3 / N_part

def theoretical_pk(tf_path, h, A_s, n_s, k_p, k_t=None, n_b=2.0):
    """Compute theoretical P_X(k) at the IC redshift from the TF file
    that was given to monofonIC.
    Returns: k_h [h/Mpc], P_cdm, P_b, P_tot   in (Mpc/h)^3.
    """
    df = pd.read_csv(tf_path, sep=r'\s+', header=None)  # robusto a tabs/espacios
    k_h   = df[0].values
    d_cdm = df[1].values
    d_b   = df[2].values
    d_tot = df[6].values

    k_phys = k_h * h
    if k_t is None:
        P_R = A_s * (k_phys / k_p) ** (n_s - 1.0)
    else:
        P_R = A_s * np.where(
            k_phys < k_t,
            (k_phys / k_p) ** (n_s - 1.0),
            (k_t   / k_p) ** (n_s - 1.0) * (k_phys / k_t) ** (n_b - 1.0)
        )
    # Convencion CAMB: T = delta/k^2 (k fisico). El prefactor correcto es
    # 2*pi^2 * k_phys * P_R * h^3  (k^+1), = aplicar 2*pi^2/k^3 sobre delta=k^2*T.
    # El original usaba /k_phys**3 (k^-3): quedaba desfasado por k_phys^4.
    fac = 2.0 * np.pi**2 * k_phys * P_R * h**3
    return k_h, fac * d_cdm**2, fac * d_b**2, fac * d_tot**2



# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main():
    print(f"Reading IC: {HDF5_PATH}")
    t0 = time.time()

    with h5py.File(HDF5_PATH, 'r') as f:
        hdr     = dict(f['Header'].attrs)
        z       = float(np.atleast_1d(hdr['Redshift'])[0])
        BoxSize = float(np.atleast_1d(hdr['BoxSize'])[0]) * h        # Mpc/h
        N_dm    = int(hdr['NumPart_Total'][1])
        has_p0  = 'PartType0' in f
        N_b     = int(hdr['NumPart_Total'][0]) if has_p0 else 0

        print(f"  z={z:.3f}  BoxSize={BoxSize:.3f} Mpc/h  N_dm={N_dm}  N_b={N_b}")

        pos_dm = f['PartType1/Coordinates'][:].astype(np.float32) * h
        vel_dm = f['PartType1/Velocities' ][:].astype(np.float32)
        m_dm   = f['PartType1/Masses'     ][:].astype(np.float32) * h

        if has_p0:
            pos_b = f['PartType0/Coordinates'][:].astype(np.float32) * h
            vel_b = f['PartType0/Velocities' ][:].astype(np.float32)
            m_b   = f['PartType0/Masses'     ][:].astype(np.float32) * h
        else:
            pos_b = vel_b = m_b = None

    pos_dm = pos_dm % BoxSize
    if has_p0:
        pos_b = pos_b % BoxSize
    print(f"  Loaded in {time.time() - t0:.1f}s")

    # Decide grids
    GRID_DM = GRID_OVERRIDE_DM if GRID_OVERRIDE_DM else natural_grid(N_dm)
    if has_p0:
        GRID_B = GRID_OVERRIDE_B if GRID_OVERRIDE_B else natural_grid(N_b)
    else:
        GRID_B = None
    GRID_TOT = GRID_OVERRIDE_TOT if GRID_OVERRIDE_TOT else max(GRID_DM, GRID_B or 0)

    k_Nyq_dm  = np.pi * GRID_DM  / BoxSize
    k_Nyq_b   = np.pi * GRID_B   / BoxSize if GRID_B else None
    k_Nyq_tot = np.pi * GRID_TOT / BoxSize

    print(f"\n  GRID_DM  = {GRID_DM}^3   k_Nyq_DM  = {k_Nyq_dm:.2f} h/Mpc")
    if has_p0:
        print(f"  GRID_B   = {GRID_B}^3   k_Nyq_b   = {k_Nyq_b:.2f} h/Mpc")
    print(f"  GRID_TOT = {GRID_TOT}^3   k_Nyq_tot = {k_Nyq_tot:.2f} h/Mpc")

    sn_dm  = shot_noise(BoxSize, N_dm)
    sn_b   = shot_noise(BoxSize, N_b) if has_p0 else None
    sn_tot = shot_noise(BoxSize, N_dm + (N_b if has_p0 else 0))
    print(f"\n  Shot noise [(Mpc/h)^3]:  DM = {sn_dm:.3e}", end='')
    if has_p0:
        print(f"   b = {sn_b:.3e}", end='')
    print(f"   tot = {sn_tot:.3e}")

    # =========================================================================
    # 1) Power spectra
    # =========================================================================
    print("\nMeasuring P(k) per species (on its natural grid)...")
    t0 = time.time()

    # DM on its own grid
    rho_dm = deposit_mass(pos_dm, m_dm, BoxSize, GRID_DM, MAS)
    delta_dm = density_to_delta(rho_dm)
    k_dm, Pk_dm = measure_pk(delta_dm, BoxSize, MAS, N_THREADS)
    del rho_dm, delta_dm

    # Baryons on their own grid
    if has_p0:
        rho_b_native = deposit_mass(pos_b, m_b, BoxSize, GRID_B, MAS)
        delta_b_native = density_to_delta(rho_b_native)
        k_b, Pk_b = measure_pk(delta_b_native, BoxSize, MAS, N_THREADS)
        del rho_b_native, delta_b_native
    else:
        k_b = Pk_b = None

    # Total on the finest grid
    rho_dm_fine = deposit_mass(pos_dm, m_dm, BoxSize, GRID_TOT, MAS)
    if has_p0:
        rho_b_fine = deposit_mass(pos_b, m_b, BoxSize, GRID_TOT, MAS)
        rho_tot = rho_dm_fine + rho_b_fine
        del rho_b_fine
    else:
        rho_tot = rho_dm_fine
    del rho_dm_fine
    delta_tot = density_to_delta(rho_tot)
    del rho_tot
    k_tot, Pk_tot = measure_pk(delta_tot, BoxSize, MAS, N_THREADS)
    del delta_tot

    print(f"  Done in {time.time() - t0:.1f}s")

    print("\nComputing theoretical P(k) from input TF...")
    k_th, P_cdm_th, P_b_th, P_tot_th = theoretical_pk(
        TF_PATH, h, A_s, n_s, k_p, k_t=K_T, n_b=N_B
    )

    # ----- Save measured P(k) CSV (separate k columns per species) -----
    df_dm  = pd.DataFrame({'k_dm':  k_dm,  'Pk_dm':  Pk_dm}).reset_index(drop=True)
    df_tot = pd.DataFrame({'k_tot': k_tot, 'Pk_tot': Pk_tot}).reset_index(drop=True)
    if Pk_b is not None:
        df_b = pd.DataFrame({'k_b': k_b, 'Pk_b': Pk_b}).reset_index(drop=True)
        df_pk = pd.concat([df_dm, df_b, df_tot], axis=1)
    else:
        df_pk = pd.concat([df_dm, df_tot], axis=1)
    pk_csv_path = OUT_DIR / f'pk_measured_{LABEL}.csv'
    df_pk.to_csv(pk_csv_path, index=False)
    print(f"  Wrote {pk_csv_path}")

    # ----- Plot 1x3 -----
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)

    # Panel 1: Total
    ax = axes[0]
    ax.loglog(k_tot, Pk_tot, 'o-', ms=3, lw=1.0, color='C0', label='measured')
    ax.loglog(k_th,  P_tot_th, '--', color='k', lw=1.5, label='input TF')
    ax.axhline(sn_tot, color='gray', ls=':', lw=1.0, label=f'shot noise = {sn_tot:.1e}')
    ax.axvline(k_Nyq_tot, color='red', ls=':', lw=1.0, alpha=0.6,
               label=f'$k_{{\\mathrm{{Nyq,tot}}}}={k_Nyq_tot:.1f}$')
    ax.set_title(f'Total (mass-weighted, Grid={GRID_TOT}³)')

    # Panel 2: DM
    ax = axes[1]
    ax.loglog(k_dm, Pk_dm, 'o-', ms=3, lw=1.0, color='C0', label='measured')
    ax.loglog(k_th, P_cdm_th, '--', color='k', lw=1.5, label='input TF')
    ax.axhline(sn_dm, color='gray', ls=':', lw=1.0, label=f'shot noise = {sn_dm:.1e}')
    ax.axvline(k_Nyq_dm, color='red', ls=':', lw=1.0, alpha=0.6,
               label=f'$k_{{\\mathrm{{Nyq,DM}}}}={k_Nyq_dm:.1f}$')
    ax.set_title(f'DM  (N={N_dm:.2e}, Grid={GRID_DM}³)')

    # Panel 3: Baryons
    ax = axes[2]
    if Pk_b is not None:
        ax.loglog(k_b, Pk_b, 'o-', ms=3, lw=1.0, color='C0', label='measured')
        ax.loglog(k_th, P_b_th, '--', color='k', lw=1.5, label='input TF')
        ax.axhline(sn_b, color='gray', ls=':', lw=1.0, label=f'shot noise = {sn_b:.1e}')
        ax.axvline(k_Nyq_b, color='red', ls=':', lw=1.0, alpha=0.6,
                   label=f'$k_{{\\mathrm{{Nyq,b}}}}={k_Nyq_b:.1f}$')
        ax.set_title(f'Baryons  (N={N_b:.2e}, Grid={GRID_B}³)')
    else:
        ax.loglog(k_th, P_b_th, '--', color='k', lw=1.5, label='input TF (no baryons in IC)')
        ax.set_title('Baryons (absent)')

    k_max_all = max(k_Nyq_tot, k_Nyq_dm, k_Nyq_b or 0) * 1.5
    for ax in axes:
        ax.set_xlabel('k [h/Mpc]')
        ax.set_xlim(2 * np.pi / BoxSize * 0.8, k_max_all)
        ax.legend(fontsize=8)
        ax.grid(True, which='both', alpha=0.3)
    axes[0].set_ylabel('P(k) [(Mpc/h)$^3$]')

    fig.suptitle(f'IC validation — {LABEL}  (z={z:.2f}, Box={BoxSize:.1f} Mpc/h)',
                 fontsize=12)
    plt.tight_layout()
    plot_path = OUT_DIR / f'pk_comparison_{LABEL}.png'
    plt.savefig(plot_path, dpi=130, bbox_inches='tight')
    print(f"  Wrote {plot_path}")
    plt.close(fig)

    # =========================================================================
    # 2) Mass histograms
    # =========================================================================
    print("\nMass histograms...")
    log_m_dm = np.log10(np.abs(m_dm))
    if has_p0:
        log_m_b = np.log10(np.abs(m_b))
        m_lo = min(log_m_dm.min(), log_m_b.min()) - 0.05
        m_hi = max(log_m_dm.max(), log_m_b.max()) + 0.05
    else:
        log_m_b = None
        m_lo = log_m_dm.min() - 0.05
        m_hi = log_m_dm.max() + 0.05
    mass_bins = np.linspace(m_lo, m_hi, NBINS_MASS + 1)
    mass_centers = 0.5 * (mass_bins[:-1] + mass_bins[1:])

    hist_m_dm, _ = np.histogram(log_m_dm, bins=mass_bins)
    df_mass = pd.DataFrame({'log10_M_center': mass_centers,
                            'log10_M_low'   : mass_bins[:-1],
                            'log10_M_high'  : mass_bins[1:],
                            'count_dm'      : hist_m_dm})
    if has_p0:
        hist_m_b, _ = np.histogram(log_m_b, bins=mass_bins)
        df_mass['count_b'] = hist_m_b
    mass_csv_path = OUT_DIR / f'mass_hist_{LABEL}.csv'
    df_mass.to_csv(mass_csv_path, index=False)
    print(f"  Wrote {mass_csv_path}")

    print("\n=== MASS SUMMARY ===")
    print(f"  DM:  N={len(m_dm):d}, "
          f"M min={m_dm.min():.3e}, max={m_dm.max():.3e}, "
          f"mean={m_dm.mean():.3e}, std/mean={m_dm.std()/m_dm.mean()*100:.3f}%")
    if has_p0:
        print(f"  b:   N={len(m_b):d}, "
              f"M min={m_b.min():.3e}, max={m_b.max():.3e}, "
              f"mean={m_b.mean():.3e}, std/mean={m_b.std()/m_b.mean()*100:.3f}%")
        n_neg = (m_b <= 0).sum()
        if n_neg > 0:
            print(f"  !!! WARNING: {n_neg} baryon particles with mass <= 0 !!!")

    # =========================================================================
    # 3) Velocity histograms
    # =========================================================================
    print("\nVelocity histograms...")
    v_all = [vel_dm.ravel()]
    if has_p0:
        v_all.append(vel_b.ravel())
    v_max = max(abs(min(v.min() for v in v_all)),
                abs(max(v.max() for v in v_all)))
    vel_bins = np.linspace(-v_max, v_max, NBINS_VEL + 1)
    vel_centers = 0.5 * (vel_bins[:-1] + vel_bins[1:])

    df_vel = pd.DataFrame({'v_center_km_s': vel_centers,
                           'v_low'        : vel_bins[:-1],
                           'v_high'       : vel_bins[1:]})
    for ci, comp in enumerate(['vx', 'vy', 'vz']):
        h_dm, _ = np.histogram(vel_dm[:, ci], bins=vel_bins)
        df_vel[f'count_dm_{comp}'] = h_dm
        if has_p0:
            h_b, _ = np.histogram(vel_b[:, ci], bins=vel_bins)
            df_vel[f'count_b_{comp}'] = h_b
    vel_csv_path = OUT_DIR / f'vel_hist_{LABEL}.csv'
    df_vel.to_csv(vel_csv_path, index=False)
    print(f"  Wrote {vel_csv_path}")

    print("\n=== VELOCITY SUMMARY (km/s) ===")
    for ci, comp in enumerate(['vx', 'vy', 'vz']):
        print(f"  DM  {comp}: mean={vel_dm[:,ci].mean():+.4f}  std={vel_dm[:,ci].std():.4f}")
    if has_p0:
        for ci, comp in enumerate(['vx', 'vy', 'vz']):
            print(f"  b   {comp}: mean={vel_b[:,ci].mean():+.4f}  std={vel_b[:,ci].std():.4f}")

    print(f"\nAll outputs in: {OUT_DIR}")
    print("Done.")


if __name__ == '__main__':
    main()
