import numpy as np
import astropy.units as u
from astropy.cosmology import Planck18 as cosmo

from evol_gal import evolve_gal
from metallicity import load_metal_tables

# ---- snapshots (needed for ti, tf and for the metal production) ----
redshifts = np.linspace(20., 5., 30)
timeSnaps = cosmo.age(redshifts).cgs.value     # [s]
snapnumber = 10
nSnaps = len(redshifts)

# delayed SN energy table (triangular indexing); placeholder values
SNenergy = np.full(nSnaps * (nSnaps - 1) // 2, 1e4)

# history of the galaxy (+ progenitors) up to the previous snapshot; placeholder values
stellarmasshistory = np.zeros(nSnaps)
stellarmasshistory[:snapnumber] = 1e5               # Msun formed per snapshot
metalmasshistory = np.zeros(nSnaps)
metalmasshistory[:snapnumber] = 1e-3                # gas metallicity per snapshot

metal_tables = load_metal_tables()                  # ../yield_table_FINAL

# ---- galaxy properties (same values as ../test_astraeus.py) ----
igm_metallicity = np.array([1e-3, 1e-3, 1e-3])
frac_mmetal_mer = np.zeros(3)
mmetal = np.array([1e5, 1e5, 1e5])

Mvir, Mvir_prog = 1e10, 9e9
Mgas = Mvir * cosmo.Om0 / cosmo.Ob0 * 1e-3
Mstar = 1e7

print("Before:")
print(" Mvir = %e" % Mvir)
print(" Mvir_prog = %e" % Mvir_prog)
print(" Mgas = %e" % Mgas)
print(" Mstar = %e" % Mstar)
print(" Metals = ", mmetal)

gal = evolve_gal(cosmo.h, cosmo.Ob0, cosmo.Om0,
                    0,                         # delayedSNfeedback (0: instantaneous, 1: delayed)
                    1,                         # localDescID
                    2,                         # numProg
                    snapnumber,                # snapnumber
                    timeSnaps[snapnumber - 1], # ti [s]
                    timeSnaps[snapnumber],     # tf [s]
                    10.,                       # dt_deltaTimeInMyr
                    Mvir,                      # Mvir
                    Mvir_prog,                 # Mvir_prog
                    100.0,                     # Rvir [ckpc]
                    Mgas,                      # Mgas
                    Mstar,                     # Mstar
                    igm_metallicity,           # igmMetallicity (total, O, Fe)
                    0.1,                       # igmDustFraction
                    frac_mmetal_mer,           # fracMmetalMer
                    mmetal,                    # Mmetal (total, O, Fe)
                    1.0e7,                     # Mdust
                    0.1,                       # fracMgasMer
                    0.01,                      # FS (star formation efficiency)
                    0.2,                       # FW (SN energy coupling)
                    SNenergy,                  # SNenergy table
                    1e-12,                     # photHI_bg
                    1. / (1. + redshifts[snapnumber]),  # scalefactor
                    8.0,                       # zreion
                    1e4,                       # temp
                    0.6,                       # mu
                    1,                         # radfeedback_model (1: Sobacchi & Mesinger 2013, 2: Gnedin 2000 & Kravtsov 2004, 3: fg_radfb_Mjeans, 4: fg_radfb_Mcool, 5: fg_radfb_TempEvol)
                    # optional: enables metal/dust/gas production by stars
                    timeSnaps=timeSnaps,
                    stellarmasshistory=stellarmasshistory,
                    metalmasshistory=metalmasshistory,
                    metal_tables=metal_tables)

# unlike the C++ wrapper, the updated values are returned (dict)
print("\nAfter:")
print(" Mvir = %e" % gal['Mvir'])
print(" Mgas = %e" % gal['Mgas'])
print(" Mstar = %e   (newMstar = %e)" % (gal['Mstar'], gal['newMstar']))
print(" Metals = ", gal['Mmetal'])
print(" Mdust = %e" % gal['Mdust'])
print(" fg = %.3f, fej = %.3f, feff = %.3f" % (gal['fg'], gal['fej'], gal['feff']))
print(" ejected: Mgas = %e, Metals = %s" % (gal['MgasEj'], gal['MmetalEj']))

# to evolve the next snapshot, store the history of this one
stellarmasshistory[snapnumber] = gal['newMstar']
metalmasshistory[snapnumber] = gal['metallicity']
