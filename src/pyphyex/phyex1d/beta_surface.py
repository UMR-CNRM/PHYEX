"""
Simple bulk surface scheme with an evaporation efficiency (beta), following the simple surface
of LMDZ (LMDZ6, libf/phylmd: calbeta_mod.f90, calcul_fluxs_mod.f90, cdrag_mod.f90):
  - E   = beta * rho * Ch * U * (qsat(Ts, Ps) - q1)
  - H   = rho * Ch * U * (cp * (Ts - T1) - g * z1)
  - u*  = sqrt(Cd) * U
with U = min_wind + |V| (LMDZ min_wind_speed, gustiness not taken into account), the neutral
coefficients (kappa / ln(1 + z1/z0))**2 (z0h for heat) and, optionally, the Louis (1982)
stability functions of the bulk Richardson number (default choice of LMDZ cdrag,
iflag_corr_sta=iflag_corr_insta=2). Over ocean, z0 can be computed with the Charnock formula
(as in LMDZ cdrag).

The module also provides a friction velocity with a Monin-Obukhov stability correction computed
from the surface fluxes (as in SURFEX, COUPLING_IDEAL_FLUX and MODE_SBLS), used when the wind
forcing is given through a roughness length.
"""

import math

from . import Cst
from .wasp import QSAT

# Louis (1982) coefficients (LMDZ cdrag)
CB, CC, CD = 5., 5., 5.
F_RI_CD_MIN = 0.1  # minimum value of the stability functions (LMDZ f_ri_cd_min)
CEPDU2 = 0.1**2  # minimum squared wind speed in the Richardson number (m2 s-2)
MIN_WIND_SPEED = 1.  # added to the wind speed in the fluxes (LMDZ min_wind_speed, m s-1)
# Charnock formula (LMDZ cdrag): z0 = 0.018 u*^2 / g + 0.11 * nu / u*
CHARNOCK, NU_AIR = 0.018, 14.E-6


def bulk_richardson(z1, t1, q1, ts, qs, speed):
    """
    Bulk Richardson number (LMDZ cdrag)
    :param z1: height of the first atmospheric level (m)
    :param t1, q1: temperature (K) and specific humidity (kg/kg) at the first level
    :param ts, qs: surface temperature (K) and specific humidity (kg/kg)
    :param speed: wind speed at the first level (m/s)
    """
    cst = Cst()
    retv = cst.Rv / cst.Rd - 1.
    rvtmp2 = cst.Cpv / cst.Cpd - 1.
    zdu2 = max(CEPDU2, speed**2)
    tsolv = ts * (1. + retv * max(qs, 0.))
    tvd = (t1 + cst.g * z1 / cst.Cpd / (1. + rvtmp2 * q1)) * (1. + retv * max(q1, 0.))
    return cst.g * z1 * (tvd - tsolv) / (zdu2 * tvd)


def drag_coefficients(z1, z0, z0h, ri, stability):
    """
    Drag coefficients for momentum and heat (LMDZ cdrag)
    :param z1: height of the first atmospheric level (m)
    :param z0, z0h: roughness lengths for momentum and heat (m)
    :param ri: bulk Richardson number
    :param stability: True to apply the Louis (1982) stability functions
    :return: (Cd, Ch)
    """
    cst = Cst()
    zzzcd = cst.Karman / math.log(1. + z1 / z0)
    cdn = zzzcd**2
    chn = zzzcd * cst.Karman / math.log(1. + z1 / z0h)
    if not stability:
        return cdn, chn
    if ri < 0.:
        zucf = 1. / (1. + 3. * CB * CC * cdn * math.sqrt(abs(ri) * (1. + z1 / z0)))
        fm = max(1. - 2. * CB * ri * zucf, F_RI_CD_MIN)
        fh = max(1. - 3. * CB * ri * zucf, F_RI_CD_MIN)
    else:
        ri = min(20., ri)
        zscf = math.sqrt(1. + CD * abs(ri))
        fm = max(1. / (1. + 2. * CB * ri / zscf), F_RI_CD_MIN)
        fh = max(1. / (1. + 3. * CB * ri * zscf), F_RI_CD_MIN)
    return cdn * fm, chn * fh


def charnock_z0(ustar):
    """
    Roughness length over ocean (Charnock formula with a smooth flow term, LMDZ cdrag)
    :param ustar: friction velocity (m/s)
    """
    cst = Cst()
    ustar = max(ustar, 1.E-3)
    return CHARNOCK * ustar**2 / cst.g + 0.11 * NU_AIR / ustar


def beta_fluxes(t1, q1, rho, u, v, z1, ts, ps, beta, z0, z0h, stability):
    """
    Surface fluxes of the beta scheme
    :param t1, q1: temperature (K) and specific humidity (kg/kg) at the first level
    :param rho: air density at the first level (kg/m3)
    :param u, v: wind components at the first level (m/s)
    :param z1: height of the first atmospheric level above the surface (m)
    :param ts: surface temperature (K)
    :param ps: surface pressure (Pa)
    :param beta: evaporation efficiency (0-1)
    :param z0: roughness length for momentum (m) or 'CHARNOCK'
    :param z0h: roughness length for heat (m), None to use z0
    :param stability: True to apply the stability functions
    :return: (sensible heat flux (W/m2), water vapour flux (kg/m2/s), friction velocity (m/s))
    """
    cst = Cst()
    qsat = QSAT(ts, ps, 'NEW')
    qs = beta * qsat + (1. - beta) * q1  # surface specific humidity
    speed = math.sqrt(u**2 + v**2)
    wind = MIN_WIND_SPEED + speed
    ri = bulk_richardson(z1, t1, q1, ts, qs, speed)
    if isinstance(z0, str):  # Charnock (z0 and drag coefficient are interdependent)
        z0_value = 1.E-4
        for _ in range(5):
            cdm, _ = drag_coefficients(z1, z0_value, z0h or z0_value, ri, stability)
            z0_value = charnock_z0(math.sqrt(cdm) * wind)
    else:
        z0_value = z0
    cdm, cdh = drag_coefficients(z1, z0_value, z0h or z0_value, ri, stability)
    sshf = rho * cdh * wind * (cst.Cpd * (ts - t1) - cst.g * z1)
    swf = beta * rho * cdh * wind * (qsat - q1)
    return sshf, swf, math.sqrt(cdm) * wind


def paulson_psim(z_o_lmo):
    """Paulson stability function for momentum (SURFEX MODE_SBLS)"""
    if z_o_lmo < 0.:
        x = (1. - 15. * z_o_lmo)**0.25
        return math.log((1. + x**2) * (1. + x)**2 / 8.) - 2. * math.atan(x) + math.pi / 2.
    return -4.7 * z_o_lmo


def mo_ustar(wind, z, z0, sfth, sfrv, theta, rv):
    """
    Friction velocity with a Monin-Obukhov stability correction computed from the surface
    fluxes (SURFEX COUPLING_IDEAL_FLUX, MODE_SBLS: USTAR and LMO functions)
    :param wind: wind speed at the first level (m/s)
    :param z: height of the first level (m)
    :param z0: roughness length (m)
    :param sfth: kinematic surface flux of potential temperature (K m/s)
    :param sfrv: kinematic surface flux of water vapour mixing ratio (kg/kg m/s)
    :param theta, rv: potential temperature (K) and mixing ratio (kg/kg) at the first level
    """
    cst = Cst()

    def ustar_func(lmo):
        if lmo is None:
            return wind * cst.Karman / math.log(z / z0)
        return wind * cst.Karman / (math.log(z / z0) - paulson_psim(z / lmo) +
                                    paulson_psim(z0 / lmo))

    def lmo_func(ustar):
        eps = (cst.Rv - cst.Rd) / cst.Rd
        thetav = theta * (1. + eps * rv)
        q0 = sfth + thetav * eps * sfrv
        if q0 == 0.:
            return None
        lmo = - max(ustar, 1.E-6)**3 / (cst.Karman * cst.g / thetav * q0)
        return None if abs(lmo) > 10000. else lmo

    ustar = ustar_func(None)
    if sfth != 0. or sfrv != 0.:
        ustar = max(ustar, 0.01)
        for _ in range(10):
            ustar = ustar_func(lmo_func(ustar))
    return ustar
