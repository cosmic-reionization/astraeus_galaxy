"""
Physical constants used by the galaxy-evolution port.

Values follow astraeus/src/const.c (365-day year), so that the conversions
are mutually consistent (YrInSec * secInYr == 1).

NOTE: evol_gal.cpp defines `YrInSec = 31557600` (Julian year) and calls the
seconds->Myr factor `MyrInSec = 3.16880878e-14`. The names below are the
ASTRAEUS ones: `secInX` converts seconds -> X, `XInSec` converts X -> seconds.
"""

Zsun = 0.0134

secInGyr = 3.170979e-17     # [Gyr / s]
secInMyr = 3.170979e-14     # [Myr / s]
secInYr = 3.170979e-8       # [yr / s]

GyrInSec = 3.1536e16        # [s / Gyr]
MyrInSec = 3.1536e13        # [s / Myr]
YrInSec = 3.1536e7          # [s / yr]

# Gravitational constant [kpc Msun^-1 (km/s)^2] (value used in starformation_SNfeedback.cpp)
G_grav = 4.30091727e-06
