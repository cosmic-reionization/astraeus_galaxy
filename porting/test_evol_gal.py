"""Smoke test of the Python port of evolve_gal (run from the porting/ directory)."""
import numpy as np
import astropy.units as u
from astropy.cosmology import Planck18 as cosmo

from evol_gal import evolve_gal
from metallicity import load_metal_tables

tables = load_metal_tables()

# snapshots and (synthetic) galaxy history
z = np.linspace(20, 5, 60)
timeSnaps = cosmo.age(z).to(u.s).value
nS = len(z)
SNenergy = np.full(nS * (nS - 1) // 2, 1e4)
snap = 40
stellarmasshistory = np.random.default_rng(1).uniform(1e5, 1e6, nS)
stellarmasshistory[snap:] = 0
metalmasshistory = np.linspace(1e-5, 1e-3, nS)
metalmasshistory[snap:] = 0

res = evolve_gal(cosmo.h, cosmo.Ob0, cosmo.Om0,
                 0,                         # delayedSNfeedback
                 0,                         # localDescID
                 2,                         # numProg
                 snap,                      # snapnumber
                 timeSnaps[snap - 1],       # ti [s]
                 timeSnaps[snap],           # tf [s]
                 10.,                       # dt_deltaTimeInMyr
                 1e10, 9e9, 30.,            # Mvir, Mvir_prog, Rvir
                 1e8, 1e7,                  # Mgas, Mstar (of the progenitors)
                 [1e-4, 5e-5, 1e-5],        # igmMetallicity (total, O, Fe)
                 1e-5,                      # igmDustFraction
                 np.zeros(3),               # fracMmetalMer
                 [1e5, 5e4, 1e4],           # Mmetal
                 1e3,                       # Mdust
                 0.,                        # fracMgasMer
                 0.01, 0.2,                 # FS, FW
                 SNenergy,
                 1e-12,                     # photHI_bg
                 1. / (1. + z[snap]),       # scalefactor
                 8.,                        # zreion
                 1e4, 0.6,                  # temp, mu
                 1,                         # radfeedback_model (1: Sobacchi & Mesinger 2013)
                 timeSnaps=timeSnaps, stellarmasshistory=stellarmasshistory,
                 metalmasshistory=metalmasshistory, metal_tables=tables)

for k, v in res.items():
    print(f'{k:15s}', v)

balance = res['MgasIni'] - res['newMstar'] + res['MgasNew'] - res['MgasEj'] - res['Mgas']
assert abs(balance) < 1e-6 * res['MgasIni'], balance
print('gas mass balance OK')
