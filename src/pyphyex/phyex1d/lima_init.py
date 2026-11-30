"""
Initialisation of the LIMA scalar variables of the 1D model.

The free aerosol concentrations (CCN and IFN) are initialised as in Meso-NH
(INIT_AEROSOL_CONCENTRATION, case without ORILAM, dust and sea salt), from the XCCN_CONC, LCCN_HOM,
XIFN_CONC and LIFN_HOM parameters of the NAM_PARAM_LIMA namelist. The other concentrations are
initialised to 0, the hydrometeor concentrations being then deduced from the mixing ratios by
the SET_CONC_LIMA PHYEX routine (called by the driver).
"""

import numpy


def _profile(conc, factor, rhodref, z_mass, homogeneous, low_conc):
    """
    Aerosol concentration profile (#/kg)
    :param conc: reference concentration (in #/cm3 for CCN, #/L for IFN)
    :param factor: conversion factor into #/m3
    :param rhodref: dry air density (kg/m3)
    :param z_mass: altitude (m)
    :param homogeneous: True for a homogeneous concentration
    :param low_conc: concentration (same units as conc) above 10 km
    """
    if homogeneous:
        return conc * factor / rhodref
    return numpy.where(z_mass <= 1000., conc * factor / rhodref,
                       numpy.where(z_mass <= 10000.,
                                   conc * factor / rhodref *
                                   numpy.exp(-numpy.log(conc / low_conc) * z_mass / 10000.),
                                   low_conc * factor / rhodref))


def init_aerosol_concentration(nml, names, rhodref, z_mass):
    """
    Initial values of the LIMA scalar variables (aerosols only, other variables are null)
    :param nml: content of the NAM_PARAM_LIMA namelist (f90nml group)
    :param names: names of the LIMA scalar variables (LIMA_NSV_OFFLINE_GET_NAMES)
    :param rhodref: dry air density profile (kg/m3)
    :param z_mass: altitude profile (m)
    :return: array (number of variables, number of levels)
    """
    def value(key, index=None, default=None):
        val = nml.get(key, default)
        if index is not None:
            val = val[index] if isinstance(val, list) else val
        return val

    sv = numpy.zeros((len(names), len(rhodref)))
    # CCN
    if value('NMOM_C', default=0) >= 2 and value('LACTI', default=False):
        for imode in range(value('NMOD_CCN', default=0)):
            name = f'CCN_FREE{imode + 1:02d}'
            if name in names:
                sv[names.index(name)] = _profile(value('XCCN_CONC', imode), 1.E6, rhodref, z_mass,
                                                 value('LCCN_HOM', default=True), 0.01)
    # IFN
    if value('NMOM_I', default=0) >= 2 and value('LNUCL', default=False) and \
       not value('LMEYERS', default=False):
        for imode in range(value('NMOD_IFN', default=0)):
            name = f'IFN_FREE{imode + 1:02d}'
            if name in names:
                sv[names.index(name)] = _profile(value('XIFN_CONC', imode), 1.E3, rhodref, z_mass,
                                                 value('LIFN_HOM', default=True), 1.)
    return sv
