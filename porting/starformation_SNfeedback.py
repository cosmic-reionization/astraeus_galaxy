"""
Python port of starformation_SNfeedback.cpp (supernova feedback).

SNenergy is the pre-computed delayed-SN table (1D, triangular indexing
SNenergy[snap*(snap-1)//2 + prevSnap - 1]) as in ASTRAEUS.
"""
import numpy as np

from constants import G_grav


def _circular_velocity(Mvir, Rvir, scalefactor):
    """circular velocity in km/s (Rvir in comoving kpc)"""
    return np.sqrt(G_grav * Mvir / (Rvir * scalefactor))


def calc_SNejection_efficiency(delayedSNfeedback, FW, SNenergy, snapnumber, Mvir, Rvir, scalefactor, fracMgasMer, MgasIni, corrFactorTimeStep, stellarmasshistory=None):
    vc = _circular_velocity(Mvir, Rvir, scalefactor)
    fw = FW / (1. + (corrFactorTimeStep - 1.) * fracMgasMer)
    Mgas = MgasIni

    if delayedSNfeedback == 1:
        SNenergyPast = calc_SNenergy_past(snapnumber, SNenergy, stellarmasshistory)
        factorSNenergyPast = 0.
        if Mgas > 0.:
            factorSNenergyPast = 1. - fw * SNenergyPast / (Mgas * vc * vc)

        SNenergyCurrent = get_SNenergy_current(snapnumber, SNenergy)
        factorSNenergyCurrent = vc * vc / (vc * vc + fw * SNenergyCurrent)

        SNejection_efficiency = factorSNenergyCurrent * max(0., factorSNenergyPast)
    else:
        # Fixed velocity in km/s, Equation (13) in Paper I
        vs = 611.
        SNejection_efficiency = vc * vc / (vc * vc + fw * vs * vs)

    return SNejection_efficiency


def calc_remaining_gasfraction(delayedSNfeedback, FW, SNenergy, snapnumber, Mvir, Rvir, scalefactor, fracMgasMer, MgasIni, corrFactorTimeStep, fej, feff):
    vc = _circular_velocity(Mvir, Rvir, scalefactor)
    fw = FW / (1. + (corrFactorTimeStep - 1.) * fracMgasMer)

    if delayedSNfeedback == 1:
        SNenergyCurrent = get_SNenergy_current(snapnumber, SNenergy)
        return (fej - feff) * (vc * vc + fw * SNenergyCurrent) / (vc * vc * (1. - feff))
    else:
        return feff * (1. - fej) / (fej * (1. - feff))


def get_SNenergy_current(snapnumber, SNenergy):
    snap = int(snapnumber)
    if snap > 0:
        return SNenergy[snap * (snap - 1) // 2 + snap - 1]
    return 0.


def calc_SNenergy_past(snapnumber, SNenergy, stellarmasshistory=None):
    """
    Energy injected by SNe from stars formed in previous snapshots,
    Equation (8) of Paper I (https://arxiv.org/pdf/2004.08401).

    stellarmasshistory[i] : stellar mass formed in snapshot i by the galaxy
                            and all its progenitors.
    If it is None, the stellar masses are taken as 1 (this is what the
    current evol_gal.cpp does, which is NOT physically correct).
    """
    snap = int(snapnumber)
    if snap < 2:
        return 0.
    prev = np.arange(1, snap)
    energies = np.asarray(SNenergy)[snap * (snap - 1) // 2 + prev - 1]
    if stellarmasshistory is None:
        return float(np.sum(energies))
    return float(np.sum(energies * np.asarray(stellarmasshistory)[prev]))
