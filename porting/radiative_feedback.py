"""
Python port of radiative_feedback.cpp.

All functions return fg, the fraction of the baryonic gas a halo can keep in
the presence of an ionising UV background.
"""
import numpy as np


def calc_radiative_feedback(hubble_h, omega_m, snapnumber, Mvir, photHI_bg, scalefactor, zreion, temp, mu, radfeedback_model):
    """
    radfeedback_model:
        1: Sobacchi & Mesinger 2013      (Mvir converted to Msun)
        2: Gnedin 2000 & Kravtsov 2004   (Mvir in h^-1 Msun)
        3: Jeans mass (extreme)
        4: cooling mass (extreme)
        5: own temperature evolution model
    If the halo has not been reionised (zreion <= 0), the Gnedin model with
    zion=8, zreion=7 is used (as in the C++ code).
    """
    z = 1. / scalefactor - 1.
    fg = 1.

    if zreion > 0.:
        if radfeedback_model == 1:
            fg = fg_radfb_Sobacchi(photHI_bg, Mvir / hubble_h, z, zreion)
        elif radfeedback_model == 2:
            fg = fg_radfb_Gnedin(Mvir, temp, mu, z, zreion, zreion, omega_m)
        elif radfeedback_model == 3:
            fg = fg_radfb_Mjeans(Mvir, temp, mu, z, omega_m)
        elif radfeedback_model == 4:
            fg = fg_radfb_Mcool(Mvir, temp, mu, z, omega_m)
        elif radfeedback_model == 5:
            fg = fg_radfb_TempEvol(Mvir, temp, mu, z, zreion, zreion, omega_m)
    else:
        fg = fg_radfb_Gnedin(Mvir, temp, mu, z, 8., 7., omega_m)

    return fg


# ---------------------------------------------------------------------------
# MASS LIMITS (all given in h^-1 Msun)
# ---------------------------------------------------------------------------
def get_Mcool(Temp, mu, z, omega_m):
    sqrt_fact = np.sqrt(Temp * 1.e-4 / (mu * (1. + z)))
    return 5.24e8 * sqrt_fact**3 / np.sqrt(omega_m)


def get_Mjeans(Temp, mu, z, omega_m):
    sqrt_fact = np.sqrt(Temp * 1.e-4 / (mu * (1. + z)))
    return 0.125 * 2.5e11 * sqrt_fact**3 / np.sqrt(omega_m)


def get_Mjeans_vir(Temp, mu, z, omega_m):
    return 0.075 * get_Mjeans(Temp, mu, z, omega_m)


# ---------------------------------------------------------------------------
# EXTREME RADIATIVE FEEDBACK DESCRIPTION
# ---------------------------------------------------------------------------
def fg_radfb_Mjeans(Mvir, Temp, mu, z, omega_m):
    Mjeans = get_Mjeans_vir(Temp, mu, z, omega_m)
    return 2.**(-Mjeans / Mvir)


def fg_radfb_Mcool(Mvir, Temp, mu, z, omega_m):
    Mcool = get_Mcool(Temp, mu, z, omega_m)
    return 0. if Mvir <= Mcool else 1.


# ---------------------------------------------------------------------------
# RADIATIVE FEEDBACK DESCRIPTION FOLLOWING SOBACCHI 2013
# ---------------------------------------------------------------------------
def fg_radfb_Sobacchi(photHI, Mvir, z, zreion):
    M0, a, b, d = 3.0e9, 0.17, -2.1, 2.5

    factor = (1. + z) / (1. + zreion)
    # NOTE: for z > zreion the base is negative -> NaN, exactly as pow() in C.
    # The caller then does min(1, NaN) = 1 (like fmin in C), i.e. no feedback.
    with np.errstate(invalid='ignore'):
        Mcrit = M0 * (photHI * 1.e12)**a * ((1. + z) * 0.1)**b * np.float64(1. - factor * factor)**d
    return 2.**(-Mcrit / Mvir)


# ---------------------------------------------------------------------------
# RADIATIVE FEEDBACK DESCRIPTION FOLLOWING GNEDIN 2000 & KRAVTSOV 2004
# ---------------------------------------------------------------------------
def _fg_from_fa(Mvir, fa, Temp, mu, omega_m):
    Mjeans = get_Mjeans(Temp, mu, 0., omega_m)
    Mcrit = 8. * Mjeans * np.sqrt(fa)**3
    tmp = Mcrit / Mvir
    return 1. / (1. + 0.26 * tmp)**3


def fg_radfb_Gnedin(Mvir, Temp, mu, z, zion, zreion, omega_m):
    return _fg_from_fa(Mvir, get_fa_Gnedin(z, zion, zreion), Temp, mu, omega_m)


def fg_radfb_TempEvol(Mvir, Temp, mu, z, zion, zreion, omega_m):
    return _fg_from_fa(Mvir, get_fa(z, zion, zreion, Temp), Temp, mu, omega_m)


def get_fa_Gnedin(z, zion, zreion):
    """factor f(a) according to Gnedin 2000 & Kravtsov 2004"""
    a = 1. / (1. + z)
    aheat = 0.
    aion = 1. / (1. + zion)
    areion = 1. / (1. + zreion)
    alpha = 6.

    if a >= areion:
        return get_fheat(a, aion, aion, aheat, alpha) + get_fion(a, areion, aion) + get_fcool(a, areion)
    elif a >= aion:
        return get_fheat(a, aion, aion, aheat, alpha) + get_fion(a, a, aion)
    else:
        return get_fheat(a, a, aion, aheat, alpha)


def get_fa(z, zion, zreion, temp):
    """factor f(a) according to own temperature model"""
    a = 1. / (1. + z)
    arec = 0.000909
    adec = 0.00398
    aion = 1. / (1. + zion)
    areion = 1. / (1. + zreion)

    if a >= areion:
        return get_frec(a, adec, arec, temp) + get_fdec(a, aion, adec, temp) + get_fion(a, areion, aion) + get_fcool(a, areion)
    elif a >= aion:
        return get_frec(a, adec, arec, temp) + get_fdec(a, aion, adec, temp) + get_fion(a, a, aion)
    elif a >= adec:
        return get_frec(a, adec, arec, temp) + get_fdec(a, a, adec, temp)
    else:
        return get_frec(a, a, arec, temp)


def get_frec(a, ap, arec, temp):
    TCMB = 2.73
    tmp1 = 1. - 2. / 3. * np.sqrt(ap / a)
    tmp2 = 1. - 2. / 3. * np.sqrt(arec / a)
    return TCMB * 3.e-4 / (a * temp) * (ap * tmp1 - arec * tmp2)


def get_fdec(a, ap, adec, temp):
    TCMB = 2.73
    tmp1 = adec / a
    # natural log, as `log` in C
    return TCMB * 3.e-4 / temp * tmp1 * (np.log(ap / adec) - 2. * (np.sqrt(ap / a) - np.sqrt(tmp1)))


def get_fheat(a, ap, aion, aheat, alpha):
    factor1 = 1. / (alpha + 2.)
    factor2 = 2. / (2 * alpha + 5.)
    tmp1 = factor1 - np.sqrt(ap / a) * factor2
    tmp2 = factor1 - np.sqrt(aheat / a) * factor2
    return 3. / a * aion**(-alpha) * (ap**(alpha + 2) * tmp1 - aheat**(alpha + 2) * tmp2)


def get_fion(a, ap, aion):
    tmp1 = 0.1 * ap * ap * (5. - 4. * np.sqrt(ap / a))
    tmp2 = 0.1 * aion * aion * (5. - 4. * np.sqrt(aion / a))
    return 3. / a * (tmp1 - tmp2)


def get_fcool(a, areion):
    return areion * (1. - areion / a * (3. - 2. * np.sqrt(areion / a)))
