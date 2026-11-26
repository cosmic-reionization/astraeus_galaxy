"""
Python port of evol_gal.cpp: evolves the properties of a galaxy for one
time step. Each C++ function has a Python counterpart with the same name.

C++ arguments passed by reference (float &Mgas, float *Mmetal, ...) are
returned instead: helper functions return tuples, `evolve_gal` returns a
dict with all the updated galaxy properties.

Units: masses in Msun (or h^-1 Msun as in the trees), Rvir in comoving kpc,
times (ti, tf, timeSnaps) in seconds.
"""
import numpy as np

from constants import secInMyr, YrInSec
from radiative_feedback import calc_radiative_feedback
from starformation_SNfeedback import calc_SNejection_efficiency, calc_remaining_gasfraction
from metallicity import compute_metal_mass, MetalParams


def evolve_gal(hubble_h, omega_b, omega_m, delayedSNfeedback, localDescID, numProg, snapnumber,
                ti, tf, dt_deltaTimeInMyr,
                Mvir, Mvir_prog, Rvir, Mgas, Mstar,
                igmMetallicity, igmDustFraction, fracMmetalMer, Mmetal, Mdust, fracMgasMer,
                FS, FW, SNenergy,
                photHI_bg, scalefactor, zreion, temp, mu, radfeedback_model,
                timeSnaps=None, stellarmasshistory=None, metalmasshistory=None,
                metal_tables=None, metal_params=MetalParams()):
    """
    Same arguments, in the same order, as evolve_gal in evol_gal.cpp.

    Mgas, Mmetal, Mdust, Mstar, Mvir_prog must be the (summed) values of the
    progenitors, as in ASTRAEUS copy_properties_to_descGal.

    Optional (needed for the metal production in produce_and_eject_metals,
    which the C++ cannot do yet because it has no galaxy history):
        timeSnaps          : cosmic time of every snapshot [s]
        stellarmasshistory : stellar mass formed per snapshot by the galaxy and its progenitors [Msun]; also used by the delayed SN feedback (delayedSNfeedback=1)
        metalmasshistory   : gas metallicity per snapshot
        metal_tables       : metallicity.load_metal_tables()
    If metal_tables/timeSnaps/histories are not given, no new gas, metals or
    dust are produced by stars (G_t = e_Z = y_d = 0), but astration and
    ejection of metals are still applied.

    Returns
    -------
    dict with the updated galaxy properties (keys named as in the C++ code).
    """
    Mmetal = np.array(Mmetal, dtype=np.float64)
    igmMetallicity = np.asarray(igmMetallicity, dtype=np.float64)

    # adjust DM mass to continuously rise
    Mvir, Rvir = correct_Mvir_to_continously_rise(Mvir, Mvir_prog, Rvir)

    # get metals and gas from inflows & progenitors
    Mgas, fracMgasMer, Mmetal, fracMmetalMer, Mdust = get_accreted_and_merged(
        omega_b, omega_m, numProg, snapnumber, igmMetallicity, igmDustFraction,
        Mvir, Mvir_prog, Mgas, fracMgasMer, Mmetal, fracMmetalMer, Mdust)

    # radiative feedback (how much gas can the galaxy keep)
    Mgas, Mmetal, Mdust, fg = apply_radFeedback_and_metals(
        hubble_h, omega_b, omega_m, snapnumber, Mvir, Mgas, Mmetal, Mdust,
        photHI_bg, scalefactor, zreion, temp, mu, radfeedback_model)

    # saving initial gas and metal masses (before SN feedback)
    MgasIni = Mgas
    MmetalIni = Mmetal.copy()

    # star formation & SN feedback
    Mgas, Mstar, newMstar, fej, feff = do_starFormation_and_SNfeedback(
        tf, ti, dt_deltaTimeInMyr, Mvir, Rvir, Mgas, fracMgasMer, MgasIni, Mstar,
        hubble_h, omega_b, omega_m, snapnumber, scalefactor, temp, mu, zreion,
        radfeedback_model, delayedSNfeedback, FS, FW, SNenergy, stellarmasshistory)

    # metal production and ejection
    met = produce_and_eject_metals(
        snapnumber, MgasIni, Mmetal, Mvir, Mgas, Mdust, newMstar, tf - ti,
        timeSnaps, stellarmasshistory, metalmasshistory, metal_tables, metal_params)

    return dict(
        Mvir=Mvir, Rvir=Rvir,
        Mgas=met['Mgas'], MgasIni=MgasIni, Mstar=Mstar, newMstar=newMstar,
        Mmetal=met['Mmetal'], MmetalIni=MmetalIni, Mdust=met['Mdust'],
        fracMgasMer=fracMgasMer, fracMmetalMer=fracMmetalMer,
        fg=fg, fej=fej, feff=feff,
        MgasNew=met['MgasNew'], MmetalNew=met['MmetalNew'], MdustNew=met['MdustNew'],
        MgasEj=met['MgasEj'], MmetalEj=met['MmetalEj'], MdustEj=met['MdustEj'],
        metallicity=met['metallicity'],     # value for metalmasshistory[snapnumber]
    )


# ---------------------------------------------------------------------------
# Correct Mvir & Rvir if Mvir is not continuously rising in trees
# ---------------------------------------------------------------------------
def correct_Mvir_to_continously_rise(Mvir, Mvir_prog, Rvir):
    if Mvir < Mvir_prog:
        Rvir *= (Mvir_prog / Mvir)**0.3333
        Mvir = Mvir_prog
    return Mvir, Rvir


# ---------------------------------------------------------------------------
# Get accreted & merged metal mass & fraction of merged gas
# ---------------------------------------------------------------------------
def get_accreted_and_merged(omega_b, omega_m, numProg, snapnumber, igmMetallicity, igmDustFraction,
                            Mvir, Mvir_prog, Mgas, fracMgasMer, Mmetal, fracMmetalMer, Mdust):
    """
    igmMetallicity : average IGM metallicity (total, O, Fe) from the previous snapshot
    Returns Mgas, fracMgasMer, Mmetal, fracMmetalMer, Mdust
    """
    Mmetal = np.array(Mmetal, dtype=np.float64)
    igmMetallicity = np.asarray(igmMetallicity, dtype=np.float64)
    MmetalAcc = np.zeros(3)

    if numProg == 0:
        Mgas = Mvir * omega_b / omega_m
        fracMgasMer = 0.
        MmetalAcc = igmMetallicity * Mgas
        Mmetal = MmetalAcc.copy()
        Mdust = igmDustFraction * Mgas
    elif Mvir_prog < Mvir:
        MgasAcc = (Mvir - Mvir_prog) * omega_b / omega_m
        Mgas += MgasAcc
        fracMgasMer = 1. - MgasAcc / Mgas
        MmetalAcc = igmMetallicity * MgasAcc
        Mmetal += MmetalAcc
        Mdust += igmDustFraction * MgasAcc

    # C++ gives NaN (0/0) when there are no metals: return 0 merged fraction instead
    with np.errstate(divide='ignore', invalid='ignore'):
        fracMmetalMer = np.where(Mmetal > 0., 1. - MmetalAcc / Mmetal, 0.)

    return Mgas, fracMgasMer, Mmetal, fracMmetalMer, Mdust


# ---------------------------------------------------------------------------
# Compute reduction of gas mass for star formation due to radiative feedback
# ---------------------------------------------------------------------------
def apply_radFeedback_and_metals(hubble_h, omega_b, omega_m, snapnumber, Mvir, Mgas, Mmetal, Mdust,
                                 photHI_bg, scalefactor, zreion, temp, mu, radfeedback_model):
    """
    Returns Mgas, Mmetal, Mdust, fg

    NOTE: as in the C++ (and in the original ASTRAEUS, where the check comes
    after Mgas is already capped) the metal and dust masses are NOT rescaled
    when the gas is removed.
    """
    # fraction of the gas that remains available for star formation in the presence of UVB
    fg = min(1., calc_radiative_feedback(hubble_h, omega_m, snapnumber, Mvir, photHI_bg,
                                         scalefactor, zreion, temp, mu, radfeedback_model))
    assert fg <= 1.

    MgasMax = fg * omega_b / omega_m * Mvir

    # Equation (3) in paper I
    Mgas = min(Mgas, MgasMax)

    return Mgas, Mmetal, Mdust, fg


# ---------------------------------------------------------------------------
# Compute stellar mass formed and gas ejected due to SN feedback
# ---------------------------------------------------------------------------
def do_starFormation_and_SNfeedback(tf, ti, dt_deltaTimeInMyr, Mvir, Rvir, Mgas, fracMgasMer, MgasIni, Mstar,
                                    hubble_h, omega_b, omega_m, snapnumber, scalefactor, temp, mu, zreion,
                                    radfeedback_model, delayedSNfeedback, FS, FW, SNenergy,
                                    stellarmasshistory=None):
    """Returns Mgas, Mstar, newMstar, fej, feff"""
    corrFactorTimeStep = get_corrFactorTimeStep(tf, ti, dt_deltaTimeInMyr, snapnumber)
    fstar = FS * corrFactorTimeStep

    # supernova feedback
    fej = calc_SNejection_efficiency(delayedSNfeedback, FW, SNenergy, snapnumber, Mvir, Rvir, scalefactor,
                                     fracMgasMer, MgasIni, corrFactorTimeStep, stellarmasshistory)

    # star formation
    feff = min(fstar, fej)
    newMstar = Mgas * feff

    # total stellar mass and final gas mass
    Mstar += newMstar

    if fej > 0.:
        Mgas = (Mgas - newMstar) * calc_remaining_gasfraction(
            delayedSNfeedback, FW, SNenergy, snapnumber, Mvir, Rvir, scalefactor,
            fracMgasMer, MgasIni, corrFactorTimeStep, fej, feff)
    else:
        Mgas = 0.

    return Mgas, Mstar, newMstar, fej, feff


def get_corrFactorTimeStep(tf, ti, dt_deltaTimeInMyr, snap):
    """(tf - ti) [s] in units of the reference time step dt_deltaTimeInMyr [Myr]"""
    if snap > 0:
        return (tf - ti) * secInMyr / dt_deltaTimeInMyr
    return 1.


# ---------------------------------------------------------------------------
# Metals produced by stars and ejected by SN
# ---------------------------------------------------------------------------
def produce_and_eject_metals(snapnumber, MgasIni, Mmetal, Mvir, Mgas, Mdust, newMstar, deltat,
                             timeSnaps=None, stellarmasshistory=None, metalmasshistory=None,
                             metal_tables=None, metal_params=MetalParams()):
    """
    MgasIni : gas mass before star formation
    Mmetal  : metal masses before star formation (MmetalIni)
    Mgas    : gas mass left after star formation and SN feedback
    deltat  : length of the time step [s]

    Returns a dict with the final Mgas, Mmetal, Mdust and the new (MgasNew,
    MmetalNew, MdustNew) and ejected (MgasEj, MmetalEj, MdustEj) masses.
    """
    snap = int(snapnumber)
    Mmetal = np.array(Mmetal, dtype=np.float64)
    tmpMgas = MgasIni

    # initial metallicities
    metallicityIni = np.zeros(3)
    dustfractionIni = 0.
    if MgasIni != 0:
        metallicityIni = Mmetal / MgasIni
        dustfractionIni = Mdust / MgasIni

    # SFR in galaxy [Msun/yr]
    sfr = YrInSec * newMstar / deltat if (snap > 0 and deltat > 0) else 0.

    # astration: metals locked in the new stars
    tmpMgas -= newMstar
    Mmetal -= metallicityIni * newMstar
    Mdust -= dustfractionIni * newMstar

    # gas & metals released by stars (Ucci et al. 2021)
    G_t = e_Z = e_Z_O = e_Z_Fe = y_d = 0.
    if metal_tables is not None and timeSnaps is not None and stellarmasshistory is not None and metalmasshistory is not None:
        G_t, e_Z, e_Z_O, e_Z_Fe, y_d = compute_metal_mass(
            snap, sfr, deltat, Mgas, Mmetal, Mdust, timeSnaps, stellarmasshistory,
            metalmasshistory, metal_tables, metal_params)
        if snap < 1:    # fix when the integration fails, returning NAN
            G_t, e_Z, e_Z_O, e_Z_Fe, y_d = np.nan_to_num([G_t, e_Z, e_Z_O, e_Z_Fe, y_d], nan=0.)

    tmpMgas += G_t + e_Z
    Mmetal += np.array([e_Z, e_Z_O, e_Z_Fe])
    Mdust += y_d

    MgasNew = G_t + e_Z
    MmetalNew = np.array([e_Z, e_Z_O, e_Z_Fe])
    MdustNew = y_d

    # the ejected masses
    if MgasIni - newMstar == 0.:
        ejectedGasFraction = 0.
    else:
        ejectedGasFraction = 1. - Mgas / (MgasIni - newMstar)
    assert -1e-6 <= ejectedGasFraction <= 1. + 1e-6, f'ejectedGasFraction = {ejectedGasFraction}'

    if Mgas > 0.:
        # metallicities before ejection; tmpMgas = MgasIni - newMstar + MgasNew
        metallicity = Mmetal / tmpMgas
        dustfraction = Mdust / tmpMgas

        MgasEj = tmpMgas * ejectedGasFraction
        MmetalEj = MgasEj * metallicity
        MdustEj = MgasEj * dustfraction

        zetaej = metal_params.metal_ejectLoadingFactor     # metal loading factor for ejection
        tmpMgas -= MgasEj
        Mmetal -= zetaej * MmetalEj
        Mdust -= zetaej * MdustEj
    else:
        MgasEj = tmpMgas
        MmetalEj = Mmetal.copy()
        MdustEj = Mdust
        tmpMgas = 0.
        Mmetal = np.zeros(3)
        Mdust = 0.

    Mmetal = np.maximum(Mmetal, 0.)
    Mdust = max(Mdust, 0.)
    Mgas = tmpMgas

    return dict(Mgas=Mgas, Mmetal=Mmetal, Mdust=Mdust,
                MgasNew=MgasNew, MmetalNew=MmetalNew, MdustNew=MdustNew,
                MgasEj=MgasEj, MmetalEj=MmetalEj, MdustEj=MdustEj,
                metallicity=Mmetal[0] / Mgas if Mgas != 0 else 0.)
