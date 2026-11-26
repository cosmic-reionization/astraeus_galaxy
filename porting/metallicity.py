"""
Python port of compute_metal_mass (metallicity.cpp / astraeus metallicity.c):
gas, metal (total, O, Fe) and dust masses released by AGB, SNII and SNIa
following Ucci et al. (2021).

The C++ version still references `thisGal` and `simParam`; here everything
it needs is passed explicitly:
    - MetalTables        : the yield tables (load_metal_tables)
    - MetalParams        : dust parameters from the ASTRAEUS ini file
    - timeSnaps          : cosmic time of each snapshot [s]
    - stellarmasshistory : stellar mass formed per snapshot [Msun]
    - metalmasshistory   : gas metallicity (Mmetal[0]/Mgas) per snapshot
"""
import os
from dataclasses import dataclass

import numpy as np

from constants import Zsun, secInGyr, secInYr, YrInSec

DEFAULT_TABLE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'yield_table_FINAL')


# ---------------------------------------------------------------------------
# Tables and parameters
# ---------------------------------------------------------------------------
@dataclass
class MetalTables:
    mass: np.ndarray            # (numMassBins,)            [Msun]
    metallicity: np.ndarray     # (numMetallicityBins,)
    imf: np.ndarray             # (numMassBins,)
    lifetime: np.ndarray        # (numMassBins,)            [Gyr]
    metalYields: np.ndarray     # (numMetallicityBins, numMassBins)
    metalYieldsO: np.ndarray
    metalYieldsFe: np.ndarray
    gasYields: np.ndarray
    dustYields: np.ndarray
    metalYields_SNIa: float
    metalYieldsO_SNIa: float
    metalYieldsFe_SNIa: float


@dataclass
class MetalParams:
    """defaults as in astraeus dconfObj.c"""
    dust_yield_SNII: float = 0.45
    fracColdGas: float = 0.5
    dust_destrEfficiency: float = 0.03
    dust_timescaleGrainGrowth: float = 3.e6
    metal_ejectLoadingFactor: float = 1.


def _read_txt(path):
    """equivalent of read_array_from_txtfile: all whitespace-separated numbers"""
    with open(path) as f:
        return np.array(f.read().split(), dtype=np.float64)


def load_metal_tables(table_dir=DEFAULT_TABLE_DIR):
    """same files as get_and_initialise_metallicity_tables in astraeus run.c"""
    rd = lambda name: _read_txt(os.path.join(table_dir, name))
    mass, Z = rd('M.dat'), rd('Z.dat')
    nM, nZ = mass.size, Z.size

    def table2d(name):
        t = rd(name)
        assert t.size == nM * nZ, f'{name}: {t.size} != {nM}*{nZ}'
        return t.reshape(nZ, nM)    # C index: [iZ * numMassBins + iM]

    imf, lifetime = rd('imf.dat'), rd('lifetimes.dat')
    assert imf.size == nM and lifetime.size == nM

    return MetalTables(
        mass=mass, metallicity=Z, imf=imf, lifetime=lifetime,
        metalYields=table2d('yields_HN_kobayashi2020.dat'),
        metalYieldsO=table2d('yields_HN_kobayashi2020_OXYGEN.dat'),
        metalYieldsFe=table2d('yields_HN_kobayashi2020_IRON.dat'),
        gasYields=table2d('return_HN_kobayashi2020.dat'),
        dustYields=table2d('yields_dust_agb.dat'),
        metalYields_SNIa=rd('yields_snia_thielemann2003.dat')[0],
        metalYieldsO_SNIa=rd('yields_snia_thielemann2003_OXYGEN.dat')[0],
        metalYieldsFe_SNIa=rd('yields_snia_thielemann2003_IRON.dat')[0],
    )


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def where(array, search):
    """
    Index of the element of the sorted `array` closest to `search`
    (vectorised version of the binary search `where` in metallicity.c;
    ties go to the lower index, out-of-range values are clipped).
    """
    array = np.asarray(array)
    n = array.size
    idx = np.searchsorted(array, search, side='left')
    lo = np.clip(idx - 1, 0, n - 1)
    hi = np.clip(idx, 0, n - 1)
    return np.where(np.abs(search - array[lo]) > np.abs(search - array[hi]), hi, lo)


def compute_yield(yields, numStarsAtFormation, indexes, index_low, index_up, lower, upper, dx):
    """trapezoidal integral of yields(Z(t-tau(m)), m) * N(m) over m in [lower, upper]"""
    integral = yields[index_low, lower] * numStarsAtFormation[lower]
    i = np.arange(lower + 1, upper)
    integral += 2. * np.sum(yields[indexes, i] * numStarsAtFormation[i])
    integral += yields[index_up, upper] * numStarsAtFormation[upper]
    return 0.5 * dx * integral


def compute(yield_, numStarsAtFormation, lower, upper, dx):
    """trapezoidal integral of a constant yield times N(m)"""
    integral = numStarsAtFormation[lower] + 2. * np.sum(numStarsAtFormation[lower + 1:upper]) + numStarsAtFormation[upper]
    return 0.5 * dx * yield_ * integral


# ---------------------------------------------------------------------------
# Main function
# ---------------------------------------------------------------------------
def compute_metal_mass(snapnumber, sfr, deltat, Mgas, Mmetal, Mdust, timeSnaps, stellarmasshistory, metalmasshistory, tables, params=MetalParams()):
    """
    Parameters
    ----------
    snapnumber          : current snapshot
    sfr                 : current star formation rate [Msun/yr]
    deltat              : length of the current time step [s]
    Mgas, Mmetal, Mdust : gas, metal (array of 3: total, O, Fe) and dust mass [Msun]
    timeSnaps           : cosmic time of the snapshots [s], length endSnap
    stellarmasshistory  : stellar mass formed in each snapshot [Msun] (only i < snapnumber used)
    metalmasshistory    : gas metallicity at each snapshot      (only i < snapnumber used)

    Returns
    -------
    G_t, e_Z, e_Z_O, e_Z_Fe, y_d : gas, metal, O, Fe and dust masses released during the time step [Msun]
    """
    t = tables
    snap = int(snapnumber)
    timeSnaps = np.asarray(timeSnaps, dtype=np.float64)
    endSnap = timeSnaps.size
    nM = t.mass.size
    dx = t.mass[1] - t.mass[0]

    # ---- time [Gyr] and SFR [Msun/yr] histories ----
    timeSnapsInGyr = secInGyr * timeSnaps
    invdeltat = np.zeros(endSnap)
    invdeltat[1:] = 1. / np.diff(timeSnaps)     # invdeltat[0] = 0 as in ASTRAEUS
    sfrHistory = np.zeros(endSnap)
    metalHistory = np.zeros(endSnap)
    sfrHistory[:snap] = YrInSec * np.asarray(stellarmasshistory, dtype=np.float64)[:snap] * invdeltat[:snap]
    metalHistory[:snap] = np.asarray(metalmasshistory, dtype=np.float64)[:snap]
    sfrHistory[snap] = sfr      # the current SFR goes to the last bin
    time = timeSnapsInGyr[snap]

    # ---- psi(t - lifetime) and Z(t - lifetime) ----
    tform = time - t.lifetime
    valid = (tform > 0) & (tform >= timeSnapsInGyr[0]) & (tform <= timeSnapsInGyr[-1])
    sfrAtFormation = np.where(valid, np.interp(tform, timeSnapsInGyr, sfrHistory), 0.)
    metallicityAtFormation = np.where(valid, np.interp(tform, timeSnapsInGyr, metalHistory), 0.)
    numStarsAtFormation = sfrAtFormation * t.imf

    # ---- AGB + SNII: metals and gas (upper mass 50: yields are zero above) ----
    lower = int(where(t.mass, 0.85))
    upper = int(where(t.mass, 50.))
    index_low = int(where(t.metallicity, metallicityAtFormation[lower]))
    index_up = int(where(t.metallicity, metallicityAtFormation[upper]))
    indexes = where(t.metallicity, metallicityAtFormation[lower + 1:upper])

    args = (numStarsAtFormation, indexes, index_low, index_up, lower, upper, dx)
    metalYieldRate_AGB_SNII = compute_yield(t.metalYields, *args)
    metalYieldRateO_AGB_SNII = compute_yield(t.metalYieldsO, *args)
    metalYieldRateFe_AGB_SNII = compute_yield(t.metalYieldsFe, *args)
    gasYieldRate = compute_yield(t.gasYields, *args)

    # ---- dust production and destruction ----
    metallicity = dustToGasRatio = 0.
    if Mgas > 0.:
        metallicity = Mmetal[0] / Mgas
        dustToGasRatio = Mdust / Mgas
    MSNblastwave = 6.8e3    # material accelerated to 100 km/s by SN blast wave

    dustProductionRate_SNII = params.dust_yield_SNII
    dustDestructionRate_SNII = (1. - params.fracColdGas) * dustToGasRatio * params.dust_destrEfficiency * MSNblastwave
    dustGraingrowthRate = (metallicity - dustToGasRatio) * params.fracColdGas * Mdust / (params.dust_timescaleGrainGrowth * Zsun)
    dustYieldRate = dustGraingrowthRate

    # AGB dust
    dustYieldRate += compute_yield(t.dustYields, *args)

    # SNII dust
    lowerD = int(where(t.mass, 8.))
    upperD = int(where(t.mass, 40.))
    dustYieldRate += compute(dustProductionRate_SNII - dustDestructionRate_SNII, numStarsAtFormation, lowerD, upperD, dx)

    # ---- SNIa: power-law delay time distribution (non-uniform binning in lifetime) ----
    lower = int(where(t.mass, 0.85))
    upper = int(where(t.mass, 8.))
    i = np.arange(lower + 1, upper + 1)
    f = sfrAtFormation * t.lifetime**-1.12
    rate_SNIa = np.sum(0.5 * 0.15242 * (f[i] + f[i - 1]) * (t.lifetime[i] - t.lifetime[i - 1]))
    # minus sign: lifetime decreases with mass
    A, f316, k = 0.028, 0.0258, 2.846
    metalYieldRateO_SNIa = -A * f316 * k * t.metalYieldsO_SNIa * rate_SNIa
    metalYieldRateFe_SNIa = -A * f316 * k * t.metalYieldsFe_SNIa * rate_SNIa
    metalYieldRate_SNIa = -A * f316 * k * t.metalYields_SNIa * rate_SNIa

    # gas returned by SNIa: m_gas^SNIa = 0.01 Msun (Sect. 2.2 of A&A 578, A87, 2015)
    gasYieldRate_SNIa = (metalYieldRate_SNIa / t.metalYields_SNIa) * 0.01

    # ---- total masses over the time step (deltat in s -> yr) ----
    G_t = secInYr * deltat * (gasYieldRate + gasYieldRate_SNIa)
    if Mgas == 0:
        return G_t, 0., 0., 0., 0.

    e_Z = secInYr * deltat * (metalYieldRate_AGB_SNII + metalYieldRate_SNIa)
    e_Z_O = secInYr * deltat * (metalYieldRateO_AGB_SNII + metalYieldRateO_SNIa)
    e_Z_Fe = secInYr * deltat * (metalYieldRateFe_AGB_SNII + metalYieldRateFe_SNIa)
    y_d = secInYr * deltat * dustYieldRate
    return G_t, e_Z, e_Z_O, e_Z_Fe, y_d
