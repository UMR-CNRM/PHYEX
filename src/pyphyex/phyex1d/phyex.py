"""
Implementation of PHYEX physics schemes
"""
# pylint: disable=no-member

import copy
import datetime
import importlib.util
import logging
import os
import sys
import tempfile

import ephem
import f90nml
import numpy
from ctypesForFortran import MISSING

from . import Phyex1DError
from . import user_dir
from . import wasp
from . import beta_surface
from . import gases
from .grid import FLUX
from .physics_base import PhysicsBase
from .namelist import find_namelist


class PHYEX(PhysicsBase):
    """
    PHYEX-based physics scheme

    This class handles the initialisation / setup of PHYEX and ECRAD.
    """

    # Number of levels added at the top and at the bottom of the columns given to the turbulence
    _NVEXT_TURB = 1

    OPTIONS_HELP = {
        **PhysicsBase.OPTIONS_HELP,
        'pyecrad': 'path to the pyecrad package directory (or its __init__.py file) to use '
                   'instead of the installed pyecrad package',
        'namel': 'namelist name or file name (with a .namel extension)',
        'dx': 'mesh size along x (m), for scale aware parametrizations',
        'dy': 'mesh size along y (m), for scale aware parametrizations',
        'budgets': 'True to add the budgets (contribution of each process, per scheme) '
                   'to the output (as bu_<scheme>_<variable>_<process> variables)',
    }

    def __init__(self, dt, method, name, tag, case, grid, prognostic_variables,
                 pyecrad=None, namel='default', dx=0., dy=0., attrs=None, budgets=False,
                 vertical_advection='centred'):
        super().__init__(dt, method, name, tag, case, grid, prognostic_variables,
                         vertical_advection)
        self.budgets = budgets
        self._kbudgets = len(self.BUDGET_VARIABLES) if budgets else 0
        self._pyphyex = None
        self.pyecrad = pyecrad
        self._pyecrad = None
        self.namel = namel
        self.full_phyex_namel = None
        self.dx = dx
        self.dy = dy
        if self.namel is not None and not isinstance(namel, dict):
            # file name, or namelist name searched in the user's directory, then in the package
            namelist_file = find_namelist(self.namel)
            if namelist_file is None:
                raise Phyex1DError(f"Namelist {self.namel} not found (in {user_dir('namelists')} "
                                   "and in the package)")

            with open(namelist_file, 'r', encoding='UTF-8') as f:
                self.namel = f90nml.read(f)

    def setup(self, init_state, duration):
        """Initialise PHYEX and ECRAD"""
        try:
            # Low-level module of the pyphyex package
            from pyphyex import lowlevel as pyphyex  # pylint: disable=import-outside-toplevel
        except ModuleNotFoundError:
            logging.error("The low-level module of the pyphyex package has not been found. " +
                          "This module is built with the PHYEX package " +
                          "(available on github). Details on the compilation " +
                          "process can be found in the PHYEX documentation.")
            raise
        self._pyphyex = pyphyex

        def set_default(nml):
            """
            Set default values for schemes
            """
            if 'PHYEX' not in nml:
                nml['PHYEX'] = {}
            nml['PHYEX']['CMICRO'] = nml['PHYEX'].get('CMICRO', 'ICE3')
            nml['PHYEX']['CSCONV'] = nml['PHYEX'].get('CSCONV', 'EDKF')
            nml['PHYEX']['CTURB'] = nml['PHYEX'].get('CTURB', 'TKEL')
            nml['PHYEX']['RAD'] = nml['PHYEX'].get('RAD', 'ECRAD')
            nml['PHYEX']['SURFACE'] = nml['PHYEX'].get('SURFACE', 'WASP')
            # BETA surface scheme: origin of beta and of the roughness lengths
            nml['PHYEX']['BETA_TYPE'] = nml['PHYEX'].get('BETA_TYPE', 'CASE')
            nml['PHYEX']['Z0_TYPE'] = nml['PHYEX'].get('Z0_TYPE', 'CASE')
            # Radiation: origin of the surface albedo and emissivity
            nml['PHYEX']['ALBEDO_TYPE'] = nml['PHYEX'].get('ALBEDO_TYPE', 'CASE')
            # Stability correction (BETA scheme and momentum flux computed from z0)
            nml['PHYEX']['LSTAB'] = nml['PHYEX'].get('LSTAB', False)
            # LIMA: CCN activation scheme (as CACTCCN in Meso-NH)
            nml['PHYEX']['CACTCCN'] = nml['PHYEX'].get('CACTCCN', 'NONE')

        with tempfile.NamedTemporaryFile() as namel:
            nml = f90nml.read(namel.name)
            if self.namel is not None:
                for k, v in self.namel.items():
                    nml[k] = v
            set_default(nml)
            nml.uppercase = True
            nml.write(namel.name, force=True)
            # First call to really initialize
            try:
                zdzmin = self.grid.get_altitude('FLUX', init_state, self.prognostic_variables).min()
            except (KeyError, Phyex1DError):
                logging.warning('Unable to compute true minimal thickness, use 20m instead')
                zdzmin = 20.
            numnml = 20
            # DIMPHYEX_t components (D is flattened into NIT, NKT, NKL, NVEXT)
            nkt = self.grid.len - 1 if self.grid.position in FLUX else self.grid.len
            nijt, nkl, nvext = 1, 1 if self.grid.ascending else -1, 0
            # First call to really initialize
            self._pyphyex.PYINI_PHYEX(
                nijt, nkt, nkl, nvext,
                'PHX1D', 33, namel.name, False, numnml, 0, 1, self._dt, zdzmin,
                nml['PHYEX']['CMICRO'], nml['PHYEX']['CSCONV'],
                nml['PHYEX']['CTURB'],
                LDCHANGEMODEL=True, LDDEFAULTVAL=True, LDREADNAM=True,
                LDCHECK=True, KPRINT=0, LDINIT=True)
            os.remove(f'fort.{numnml}')
            numnml = 21
            # Second call to only write the namelist
            self._pyphyex.PYINI_PHYEX(
                nijt, nkt, nkl, nvext,
                'PHX1D', 33, namel.name, False, numnml, 0, 1, self._dt, zdzmin,
                nml['PHYEX']['CMICRO'], nml['PHYEX']['CSCONV'],
                nml['PHYEX']['CTURB'],
                LDCHANGEMODEL=False, LDDEFAULTVAL=False, LDREADNAM=False,
                LDCHECK=False, KPRINT=1, LDINIT=False)
            self.full_phyex_namel = f90nml.read(f'fort.{numnml}')
            # The PHYEX group (scheme choices of the 1D model) is not a PHYEX namelist
            self.full_phyex_namel['PHYEX'] = copy.deepcopy(nml['PHYEX'])
            set_default(self.full_phyex_namel)
            # Minimum value for TKE (only with the TKE turbulence scheme)
            self.tkemin = self.full_phyex_namel['NAM_TURBn']['XTKEMIN'] \
                if self.full_phyex_namel['PHYEX']['CTURB'] == 'TKEL' else None
            os.remove(f'fort.{numnml}')

        # Number of water species, LIMA scalar variables
        cmicro = self.full_phyex_namel['PHYEX']['CMICRO']
        if cmicro == 'LIMA':
            self.krr = 7 if self.full_phyex_namel['NAM_PARAM_LIMA'].get('NMOM_H', 0) >= 1 else 6
            nsv = self._pyphyex.PYLIMA_NSV_OFFLINE_GET_SIZE()
            names = [str(name).strip() for name in
                     self._pyphyex.PYLIMA_NSV_OFFLINE_GET_NAMES(nsv)] if nsv > 0 else []
            self.lima_names = names
            self.scalar_variables = ['lima_' + name for name in names]
        else:
            self.krr = {'ICE3': 6, 'ICE4': 7}.get(cmicro, 6)
            self.lima_names = []
            self.scalar_variables = []

        # Budget configuration (always set because the configuration is kept by the library
        # from one experiment to the other)
        active = [self.budgets] * len(self.BUDGET_VARIABLES)
        if self.krr < 7:
            active[self.BUDGET_VARIABLES.index('RH')] = False
        self._pyphyex.PYBUDGET_OFFLINE_CONF(len(active), numpy.array(active))
        self._budget_active = [var for var, act in zip(self.BUDGET_VARIABLES, active) if act]

        # ECRAD SETUP
        if nml['PHYEX']['RAD'] == 'ECRAD' and self.case.radiation == 'on':
            try:
                if self.pyecrad is None:
                    # installed pyecrad package
                    import pyecrad  # pylint: disable=import-outside-toplevel
                else:
                    # We import the pyecrad package by path
                    package_dir = os.path.abspath(self.pyecrad)
                    if not os.path.isdir(package_dir):
                        package_dir = os.path.dirname(package_dir)
                    spec = importlib.util.spec_from_file_location(
                        'pyecrad', os.path.join(package_dir, '__init__.py'),
                        submodule_search_locations=[package_dir])
                    pyecrad = importlib.util.module_from_spec(spec)
                    sys.modules['pyecrad'] = pyecrad
                    spec.loader.exec_module(pyecrad)
            except ModuleNotFoundError:
                logging.error("The module pyecrad has not been found.")
                raise

            # The namelist must contain the "radiation" group (data files are taken
            # from the pyecrad package if they are installed with it)
            self._pyecrad = pyecrad.Ecrad(nml)

    def build_init_state(self, init_state):
        """
        Build the initial state
        When budgets are activated, the budget variables are only known after a call to
        the parametrisations; a first time step is done (on a copy of the initial state) to
        get them.
        """
        init_state = super().build_init_state(init_state)
        if self.full_phyex_namel['PHYEX']['CMICRO'] == 'LIMA':
            self._lima_init_state(init_state)
        if self.budgets:
            self._budget_keys = None
            probe = self.execute(copy.deepcopy(init_state), self._dt, 1)
            self._budget_keys = sorted(k for k in probe if k.startswith('bu_'))
            for key in self._budget_keys:
                init_state[key] = numpy.zeros(init_state['P'].shape)
        return init_state

    def _init_aerosol_concentration(self, rhodref, z_mass):
        """
        Initial values of the LIMA scalar variables (aerosols only, other variables are null)
        The free aerosol concentrations (CCN and IFN) are initialised as in Meso-NH
        (INIT_AEROSOL_CONCENTRATION, case without ORILAM, dust and sea salt), from the
        XCCN_CONC, LCCN_HOM, XIFN_CONC and LIFN_HOM parameters of the NAM_PARAM_LIMA namelist.
        :param rhodref: dry air density profile (kg/m3)
        :param z_mass: altitude profile (m)
        :return: array (number of LIMA variables, number of levels)
        """
        nml = self.full_phyex_namel['NAM_PARAM_LIMA']
        names = self.lima_names

        def value(key, index=None, default=None):
            """Value of a namelist key (index-th element for an array)"""
            val = nml.get(key, default)
            if index is not None:
                val = val[index] if isinstance(val, list) else val
            return val

        def profile(conc, factor, homogeneous, low_conc):
            """
            Aerosol concentration profile (#/kg)
            :param conc: reference concentration (in #/cm3 for CCN, #/L for IFN)
            :param factor: conversion factor into #/m3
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

        sv = numpy.zeros((len(names), len(rhodref)))
        # CCN
        if value('NMOM_C', default=0) >= 2 and value('LACTI', default=False):
            for imode in range(value('NMOD_CCN', default=0)):
                name = f'CCN_FREE{imode + 1:02d}'
                if name in names:
                    sv[names.index(name)] = profile(value('XCCN_CONC', imode), 1.E6,
                                                    value('LCCN_HOM', default=True), 0.01)
        # IFN
        if value('NMOM_I', default=0) >= 2 and value('LNUCL', default=False) and \
           not value('LMEYERS', default=False):
            for imode in range(value('NMOD_IFN', default=0)):
                name = f'IFN_FREE{imode + 1:02d}'
                if name in names:
                    sv[names.index(name)] = profile(value('XIFN_CONC', imode), 1.E3,
                                                    value('LIFN_HOM', default=True), 1.)
        return sv

    def _lima_init_state(self, init_state):
        """
        Initial values of the LIMA variables: aerosol concentrations as in Meso-NH
        (INIT_AEROSOL_CONCENTRATION), then hydrometeor concentrations deduced from the mixing
        ratios (SET_CONC_LIMA); ice and precipitation fractions set to 0
        :param init_state: initial state, completed by the LIMA variables
        """
        pressure = self.grid.get_pressure('MASS', init_state, self.prognostic_variables)
        z_mass = self.grid.get_altitude('MASS', init_state, self.prognostic_variables)
        rmix = [init_state[var] for var in ('rv', 'rc', 'rr', 'ri', 'rs', 'rg', 'rh')[:self.krr]]
        rhodref = pressure / ((self.cst.Rd + init_state['rv'] * self.cst.Rv) * init_state['T'])
        sv = self._init_aerosol_concentration(rhodref, z_mass)
        if len(self.lima_names) > 0:
            x = numpy.newaxis
            _, sv = self._pyphyex.PYSET_CONC_LIMA(
                len(self.lima_names), 1, len(pressure), 1 if self.grid.ascending else -1, 0,
                self.krr, 1, 'INI2', rhodref[:, x], numpy.array(rmix)[:, :, x], sv[:, :, x],
                ODLBC=False)  # optional logicals must be present (pybinding limitation)
            sv = sv[:, :, 0]
        for ivar, var in enumerate(self.scalar_variables):
            init_state[var] = sv[ivar]
        for var in ('ICEFR', 'PRCFR'):
            init_state[var] = numpy.zeros(pressure.shape)

    def _lima_activation_velocity(self, state, time, z_mass, pressure):
        """
        Vertical velocity used by LIMA for the activation of the aerosols, computed as in Meso-NH
        (XWT_ACT_NUC in MODEL_n): vertical velocity, plus the prescribed large-scale vertical
        velocity, plus (2/3 TKE)**0.5 if LACTTKE (with a turbulence scheme)
        :param state: state dictionary
        :param time: current time (s)
        :param z_mass, pressure: altitude and pressure profiles
        """
        w_act = numpy.array(state['w'], copy=True)
        if self.case.forc_wa == 1:
            coord = z_mass if self.grid.kind in ('H', 'hybridH') else pressure
            with self.case:
                interp = self.case.get_interpolator('wa', self.grid)
                w_act += interp(numpy.column_stack(([time] * len(coord), coord)))
        if self.full_phyex_namel['PHYEX']['CTURB'] != 'NONE' and \
           self.full_phyex_namel['NAM_PARAM_LIMA'].get('LACTTKE', True):
            w_act += (2. / 3. * numpy.maximum(state['tke'], 0.))**0.5
        return w_act

    def _wasp_surface_fluxes(self, state, t1, q1, exner1, rho1, u1, v1, zgrd):
        """
        Surface fluxes computed by the WASP scheme (see the wasp module), from a prescribed
        surface temperature
        :param state: state dictionary (surface temperature, surface pressure)
        :param t1, q1, exner1, rho1: temperature (K), specific humidity (kg/kg), Exner function
                                     and density (kg/m3) at the first level
        :param u1, v1: wind components at the first level (m/s)
        :param zgrd: height of the first level above the surface (m)
        :return: (sensible heat flux (W/m2), water vapour flux (kg/m2/s), friction velocity (m/s))
        """
        if self.case.surface_forcing_temp == 'none':
            raise Phyex1DError('surface_forcing_temp == none needs a prognostic surface '
                               'temperature, not available with WASP')
        if self.case.surface_forcing_moisture == 'beta':
            raise Phyex1DError("surface_forcing_moisture == beta is not handled by WASP, "
                               "use SURFACE='BETA'")
        ts_name = 'Ts' if self.case.surface_type == 'ocean' else 'Tskin'
        if ts_name not in state:
            raise Phyex1DError(f'WASP needs the surface temperature ({ts_name}), '
                               'not found in the case description')
        wind = numpy.sqrt(u1**2 + v1**2)
        exner_surf = (state['Ps'] / 1.E5) ** (self.cst.Rd / self.cst.Cpd)
        # TODO, filled precip in precipitation rate (kg/s/m2)
        precip = 0.
        wave_height = 0.
        wave_peak_period = 0.
        return wasp.WASP_FLUX(t1, q1, exner1, rho1, wind, zgrd, zgrd, state[ts_name],
                              exner_surf, state['Ps'], precip, wave_height, wave_peak_period)

    def _beta_surface_fluxes(self, state, time, t1, q1, rho1, u1, v1, zgrd):
        """
        Surface fluxes computed by the BETA scheme (see the beta_surface module)
        :param state: state dictionary (surface temperature, surface pressure, z0, z0h)
        :param time: current time (s)
        :param t1, q1, rho1: temperature (K), specific humidity (kg/kg) and density (kg/m3) at
                             the first level
        :param u1, v1: wind components at the first level (m/s)
        :param zgrd: height of the first level above the surface (m)
        :return: (sensible heat flux (W/m2), water vapour flux (kg/m2/s), friction velocity (m/s))
        """
        nml = self.full_phyex_namel['PHYEX']
        if self.case.surface_forcing_temp == 'none':
            raise Phyex1DError('surface_forcing_temp == none needs a prognostic surface '
                               'temperature, not available with the BETA scheme')
        ts_name = 'Ts' if self.case.surface_type == 'ocean' else 'Tskin'
        if ts_name not in state:
            raise Phyex1DError(f'The BETA scheme needs the surface temperature ({ts_name}), '
                               'not found in the case description')

        # Evaporation efficiency
        if nml['BETA_TYPE'] == 'CONSTANT':
            if 'BETA' not in nml:
                raise Phyex1DError("BETA_TYPE='CONSTANT' needs the BETA key in the PHYEX "
                                   "namelist group")
            beta = float(nml['BETA'])
        elif nml['BETA_TYPE'] == 'CASE':
            with self.case:
                if self.case.contains('beta'):
                    beta = float(self.case.get_interpolator('beta', self.grid)([time])[0])
                elif self.case.surface_forcing_moisture == 'beta':
                    raise Phyex1DError("surface_forcing_moisture == beta but no beta variable "
                                       "in the case description")
                elif self.case.surface_type in ('ocean', 'seaice', 'landice'):
                    beta = 1.
                else:
                    raise Phyex1DError("beta must be given for a land surface (beta variable of "
                                       "the case description, or BETA_TYPE='CONSTANT' and BETA "
                                       "in the PHYEX namelist group)")
        else:
            raise Phyex1DError(f"Wrong BETA_TYPE: {nml['BETA_TYPE']}")

        # Roughness lengths
        if nml['Z0_TYPE'] == 'CASE':
            if 'z0' not in state:
                raise Phyex1DError("Z0_TYPE='CASE' but no z0 in the case description")
            z0 = float(state['z0'])
            z0h = float(state['z0h']) if 'z0h' in state else None
        elif nml['Z0_TYPE'] == 'CONSTANT':
            if 'Z0' not in nml:
                raise Phyex1DError("Z0_TYPE='CONSTANT' needs the Z0 key in the PHYEX namelist "
                                   "group")
            z0 = float(nml['Z0'])
            z0h = float(nml['Z0H']) if 'Z0H' in nml else None
        elif nml['Z0_TYPE'] == 'CHARNOCK':
            z0 = 'CHARNOCK'
            z0h = float(nml['Z0H']) if 'Z0H' in nml else None
        else:
            raise Phyex1DError(f"Wrong Z0_TYPE: {nml['Z0_TYPE']}")

        result = beta_surface.beta_fluxes(
            float(t1), float(q1), float(rho1), float(u1), float(v1), float(zgrd),
            float(state[ts_name]), float(state['Ps']), beta, z0, z0h, bool(nml['LSTAB']))
        # numpy values (and not python floats) because they can be put in the state
        return tuple(numpy.float64(value) for value in result)

    def _adjustment(self, state, timestep, rmix, rsrc, theta, thetas, sv, svs, rhodref, rhodj,
                    exner, pressure, z_mass, sigqsat, mfconv, dthrad, w_act):
        """
        Saturation adjustment: LIMA_ADJUST_SPLIT for LIMA, ICE_ADJUST otherwise
        :param state: state dictionary (CF, and ICEFR for LIMA, are updated)
        :param timestep: timestep (s)
        :param rmix: list of the 7 mixing ratios (rv, rc, rr, ri, rs, rg, rh)
        :param rsrc: list of the 7 mixing ratio sources (s-1)
        :param theta, thetas: potential temperature and its source
        :param sv, svs: LIMA scalar variables and their sources (number of variables, levels)
        :param rhodref, rhodj, exner, pressure, z_mass: dry density, dry density times volume,
                                                      Exner function, pressure, altitude
        :param sigqsat, mfconv, dthrad: PHYEX arguments
        :param w_act: vertical velocity for the activation (LIMA only)
        :return: (list of the 7 mixing ratio sources, thetas, src, hlc_hrc, hlc_hcf, hli_hri,
                  hli_hcf, sv, svs)
        """
        rv, rc, rr, ri, rs, rg, rh = rmix
        rvs, rcs, rrs, ris, rss, rgs, rhs = rsrc
        krr = self.krr
        ksv = len(self.scalar_variables)
        nijt, nkt = 1, len(pressure)
        x = numpy.newaxis
        empty_soa = numpy.zeros((0, nkt, nijt))  # no secondary organic aerosols
        if self.full_phyex_namel['PHYEX']['CMICRO'] == 'LIMA':
            nml = self.full_phyex_namel
            prm = numpy.array([rv, rc, rr, ri, rs, rg, rh][:krr])[:, :, x]
            prs = numpy.array([rvs, rcs, rrs, ris, rss, rgs, rhs][:krr])[:, :, x]
            result = self._pyphyex.PYLIMA_ADJUST_SPLIT(
                ksv, nijt, nkt, 1 if self.grid.ascending else -1, 0, self._kbudgets, krr,
                nml['NAM_NEBn']['CCONDENS'], nml['NAM_NEBn']['CLAMBDA3'], 0, 0, 0,
                False, False, False,
                nml['NAM_NEBn']['LSUBG_COND'], nml['NAM_NEBn']['LSIGMAS'], timestep,
                sigqsat, rhodref[:, x], rhodj[:, x], exner[:, x], state['sigs'][:, x],
                False, mfconv[:, x], pressure[:, x], z_mass[:, x], dthrad[:, x],
                w_act[:, x], prm, prs, sv[:, :, x], svs[:, :, x],
                nml['PHYEX']['CACTCCN'], sv[:, :, x].copy(), empty_soa, empty_soa,
                thetas[:, x], True,
                state['rc_MF'][:, x], state['ri_MF'][:, x], state['CF_MF'][:, x],
                PWEIGHT_MF_CLOUD=state['WEIGHT_MF_CLOUD'][:, x],
                PHLC_HRC_MF=state['HLC_HRC_MF'][:, x],
                PHLC_HCF_MF=state['HLC_HCF_MF'][:, x],
                PHLI_HRI_MF=state['HLI_HRI_MF'][:, x],
                PHLI_HCF_MF=state['HLI_HCF_MF'][:, x])
            (prs, svs, _, thetas, src, cldfr, icefr,
             hlc_hrc, hlc_hcf, hli_hri, hli_hcf) = result
            prs, svs = prs[:, :, 0], svs[:, :, 0]
            thetas, src, hlc_hrc, hlc_hcf, hli_hri, hli_hcf = \
                (array[:, 0] for array in (thetas, src, hlc_hrc, hlc_hcf, hli_hri, hli_hcf))
            state['CF'], state['ICEFR'] = cldfr[:, 0], icefr[:, 0]
            rvs, rcs, rrs, ris, rss, rgs = prs[:6]
            if krr == 7:
                rhs = prs[6]
            sv = svs * timestep
        else:
            result = self._pyphyex.PYICE_ADJUST(
                nijt, nkt, 1 if self.grid.ascending else -1, 0,
                krr, 'DEPO', timestep,
                sigqsat, rhodj[:, x],
                exner[:, x], rhodref[:, x], state['sigs'][:, x], False,
                mfconv[:, x], pressure[:, x], z_mass[:, x], exner[:, x],
                state['CF_MF'][:, x], state['rc_MF'][:, x],
                state['ri_MF'][:, x], state['WEIGHT_MF_CLOUD'][:, x], rv[:, x],
                rc[:, x], rvs[:, x], rcs[:, x],
                theta[:, x], thetas[:, x],
                True, rr[:, x], ri[:, x],
                ris[:, x], rs[:, x], rg[:, x], self._kbudgets,
                PRH=rh[:, x] if krr == 7 else MISSING,
                PHLC_HRC_MF=state['HLC_HRC_MF'][:, x],
                PHLC_HCF_MF=state['HLC_HCF_MF'][:, x],
                PHLI_HRI_MF=state['HLI_HRI_MF'][:, x],
                PHLI_HCF_MF=state['HLI_HCF_MF'][:, x])
            result = [array[:, 0] for array in result]
            (_, _, _, _, _, rvs, rcs, thetas, src, state['CF'], ris, _, _, _, _,
             hlc_hrc, hlc_hcf, hli_hri, hli_hcf) = result
        return ([rvs, rcs, rrs, ris, rss, rgs, rhs], thetas, src, hlc_hrc, hlc_hcf, hli_hri,
                hli_hcf, sv, svs)

    # Surface radiative properties used when they are not given by the case (values of SURFEX):
    # diffuse albedo, coefficient of the direct albedo of Taylor et al. (1996) and emissivity
    # of the ocean, albedo and emissivity of the sea ice
    OCEAN_DIFFUSE_ALBEDO = 0.06
    OCEAN_TA96_COEF = 0.037
    OCEAN_EMISSIVITY = 0.96
    SEAICE_ALBEDO = 0.71
    SEAICE_EMISSIVITY = 0.97

    def _surface_radiative_properties(self, state, cos_solar_zenith_angle):
        """
        Surface albedo and emissivity given to the radiation scheme
          - ALBEDO_TYPE='CONSTANT': ALBEDO and EMISSIVITY keys of the PHYEX namelist group
          - ALBEDO_TYPE='CASE' (default): values of the case description (alb and emis);
            otherwise, values depending on the surface type, as in SURFEX: over ocean, direct
            albedo of Taylor et al. (1996) (CSEA_ALB='TA96'), diffuse albedo 0.06, emissivity
            0.96; over sea ice, albedo 0.71 and emissivity 0.97; error over land and land ice
        :param state: state dictionary (albedo and emissivity are used, if present)
        :param cos_solar_zenith_angle: cosine of the solar zenith angle, (ncol)
        :return: (diffuse albedo, direct albedo, emissivity), each dimensioned (ncol)
        """
        nml = self.full_phyex_namel['PHYEX']
        ones = numpy.ones(cos_solar_zenith_angle.shape)
        if nml['ALBEDO_TYPE'] == 'CONSTANT':
            missing = [key for key in ('ALBEDO', 'EMISSIVITY') if key not in nml]
            if missing:
                raise Phyex1DError("ALBEDO_TYPE='CONSTANT' needs the " + ' and '.join(missing) +
                                   " key(s) in the PHYEX namelist group")
            albedo = ones * float(nml['ALBEDO'])
            return albedo, albedo.copy(), ones * float(nml['EMISSIVITY'])
        if nml['ALBEDO_TYPE'] != 'CASE':
            raise Phyex1DError(f"Wrong ALBEDO_TYPE: {nml['ALBEDO_TYPE']}")
        surface_type = self.case.surface_type
        hint = ("must be given for a land or land ice surface (alb and emis variables of the case "
                "description, or ALBEDO_TYPE='CONSTANT' with ALBEDO and EMISSIVITY in the PHYEX "
                "namelist group)")
        # Albedo
        if 'albedo' in state:
            albedo = ones * state['albedo']
            albedo_direct = albedo.copy()
        elif surface_type == 'ocean':
            albedo = ones * self.OCEAN_DIFFUSE_ALBEDO
            albedo_direct = self.OCEAN_TA96_COEF / \
                (1.1 * numpy.maximum(cos_solar_zenith_angle, 0.) ** 1.4 + 0.15)
        elif surface_type == 'seaice':
            albedo = ones * self.SEAICE_ALBEDO
            albedo_direct = albedo.copy()
        else:
            raise Phyex1DError('The surface albedo ' + hint)
        # Emissivity
        if 'emissivity' in state:
            emissivity = ones * state['emissivity']
        elif surface_type == 'ocean':
            emissivity = ones * self.OCEAN_EMISSIVITY
        elif surface_type == 'seaice':
            emissivity = ones * self.SEAICE_EMISSIVITY
        else:
            raise Phyex1DError('The surface emissivity ' + hint)
        return albedo, albedo_direct, emissivity

    def _ecrad(self, state, timestep, timestep_number, temperature, rv, rc, ri, qdm):
        """
        Call to ecRad
        :param state: state dictionary
        :param timestep: timestep (s)
        :param timestep_number: current time step number
        :param temperature, rv, rc, ri: temperature and mixing ratio profiles
        :param qdm: dry air fraction
        :return: the ecRad result (pyecrad exec method), arrays being dimensioned
                 (ncol, nlev) with the top of atmosphere first
        """
        nijt, nkt = 1, len(temperature)
        order = -1 if self.grid.ascending else 1
        pressure_flux = self.grid.get_pressure('FLUX', state, self.prognostic_variables)
        temperature_flux = numpy.ndarray(pressure_flux.shape)
        temperature_flux[1:-1] = .5 * (temperature[1:] + temperature[:-1])
        tskin = state['Ts' if self.case.surface_type == 'ocean' else 'Tskin']
        if self.grid.ascending:
            temperature_flux[0] = tskin
            temperature_flux[-1] = temperature[-1]
        else:
            temperature_flux[-1] = tskin
            temperature_flux[0] = temperature[0]

        x = numpy.newaxis
        date = datetime.datetime.fromisoformat(self.case.start_date) + \
            datetime.timedelta(seconds=timestep * timestep_number)
        solar_irradiance = state.get('SolarIrradiance', 1366.)
        spectral_solar_cycle_multiplier = 0.
        if 'sza' in state:
            cos_solar_zenith_angle = numpy.ones((nijt, )) * state['sza']
        else:
            obs = ephem.Observer()
            obs.lat = str(state['lat'])
            obs.long = str(state['lon'])
            obs.date = date
            sun = ephem.Sun(obs)
            sun.compute(obs)
            cos_solar_zenith_angle = numpy.ones((nijt, )) * \
                numpy.cos(numpy.pi / 2. - sun.alt)
        fractional_std = numpy.ones((nkt, )) * 1.  # could be computed by the cloud scheme
        q_liquid = rc * qdm
        # Simple distinction between land (10um) and ocean (13um) by Zhang and Rossow
        re_liquid = (13. if self.case.surface_type == 'ocean' else 10.)
        re_liquid = numpy.ones((nkt, )) * re_liquid * 1.E-6  # convert in m
        q_ice = ri * qdm
        # Liou and Ou
        temperature_c = numpy.minimum(temperature - self.cst.Tt, -0.1)
        re_ice = 326.3 + temperature_c * \
            (12.42 + temperature_c * (0.197 + temperature_c * 0.0012))
        re_ice = numpy.minimum(numpy.maximum(re_ice, 40), 130) * 1.E-6
        tskin = numpy.ones((nijt, )) * tskin
        sw_albedo, sw_albedo_direct, lw_emissivity = \
            self._surface_radiative_properties(state, cos_solar_zenith_angle)
        q = rv * qdm
        # Other radiatively active gases: well-mixed gases and ozone climatology, as in Meso-NH
        o3 = gases.ozone(pressure_flux, state['lat'], date)

        # pyecrad arrays are dimensioned (ncol, nlev), top of atmosphere first.
        # The cloud overlap parameter is not given: ecRad computes it from the overlap
        # decorrelation length (pyecrad default, 2 km) and applies the overlap scheme of the
        # namelist (OVERLAP_SCHEME_NAME)
        return self._pyecrad.exec(
            pressure_flux[x, ::order], temperature_flux[x, ::order],
            cos_solar_zenith_angle, tskin, sw_albedo, lw_emissivity,
            cloud_fraction=state['CF'][x, ::order],
            fractional_std=fractional_std[x, ::order],
            q_liquid=q_liquid[x, ::order], re_liquid=re_liquid[x, ::order],
            q_ice=q_ice[x, ::order], re_ice=re_ice[x, ::order],
            sw_albedo_direct=sw_albedo_direct,
            solar_irradiance=solar_irradiance,
            spectral_solar_cycle_multiplier=spectral_solar_cycle_multiplier,
            h2o=q[x, ::order], h2o_unit=self._pyecrad.IMassMixingRatio,
            o3=o3[x, ::order], o3_unit=self._pyecrad.IMassMixingRatio,
            **{gas: numpy.full((nijt, nkt), value)
               for gas, value in gases.WELL_MIXED_GASES.items()})

    def _mass_level_distances(self, z_mass, z_flux):
        """
        Distances between consecutive mass levels, on the flux levels (index k: distance between
        the mass level k and the mass level under it, on the flux level under the mass level k),
        as the PDZZ metric coefficient of Meso-NH (DZM(MZF(PZZ))). At the ground, the mass level
        under the ground is supposed symmetric of the first mass level with respect to the ground.
        :param z_mass, z_flux: altitudes of the mass and flux levels (in the grid order)
        :return: distances (m), in the grid order
        """
        order = 1 if self.grid.ascending else -1
        z_mass, z_flux = z_mass[::order], z_flux[::order]
        dzm = numpy.empty(z_mass.shape)
        dzm[0] = 2. * (z_mass[0] - z_flux[0])
        dzm[1:] = z_mass[1:] - z_mass[:-1]
        return dzm[::order]

    def _shallow(self, state, timestep, rmix, theta, sv, svs, rhodj, rhodref, pressure, exner,
                 dzm, z_flux, sfth, sfrv):
        """
        Shallow convection (EDKF mass-flux scheme, SHALLOW_MF)
        :param state: state dictionary (u, v, tke, and the mass-flux cloud variables rc_MF,
                      ri_MF, CF_MF, HLC_*_MF, HLI_*_MF and WEIGHT_MF_CLOUD, which are updated)
        :param timestep: timestep (s)
        :param rmix: list of the 7 mixing ratios (rv, rc, rr, ri, rs, rg, rh)
        :param theta: potential temperature
        :param sv, svs: scalar variables and their sources (number of variables, levels)
        :param rhodj, rhodref, pressure, exner: dry density times volume, dry density, pressure,
                                                Exner function
        :param dzm, z_flux: distances between consecutive mass levels (on the flux levels, see
                            _mass_level_distances) and altitudes of the flux levels
        :param sfth, sfrv: surface fluxes of potential temperature and of vapour mixing ratio
        :return: (du_mf, dv_mf, dtke_mf, dthl_mf, drt_mf, dsv_mf, sigs_mf, flxzthvmf, flxzumf,
                  flxzvmf): tendencies, subgrid standard deviation of s and fluxes used by the
                  turbulence scheme
        """
        krr = self.krr
        ksv = len(self.scalar_variables)
        nijt, nkt = 1, len(pressure)
        # Updraft properties
        pthl_up = numpy.zeros((nkt, ))
        prt_up = numpy.zeros((nkt, ))
        prv_up = numpy.zeros((nkt, ))
        prc_up = numpy.zeros((nkt, ))
        pri_up = numpy.zeros((nkt, ))
        pu_up = numpy.zeros((nkt, ))
        pv_up = numpy.zeros((nkt, ))
        ptke_up = numpy.zeros((nkt, ))
        pthv_up = numpy.zeros((nkt, ))
        pw_up = numpy.zeros((nkt, ))
        pfrac_up = numpy.zeros((nkt, ))
        pemf = numpy.zeros((nkt, ))
        ptaufunc = numpy.zeros((nkt, ))

        # Other arrays
        rm = numpy.array(rmix)
        if self.grid.ascending:
            z_flux_trunc = z_flux[:-1]
        else:
            z_flux_trunc = z_flux[1:]

        x = numpy.newaxis
        result = self._pyphyex.PYSHALLOW_MF(
            nijt, nkt, 1 if self.grid.ascending else -1,
            0, krr, 2, 3, ksv, False, 0, 0,
            timestep, dzm[:, x], z_flux_trunc[:, x], rhodj[:, x],
            rhodref[:, x], pressure[:, x], exner[:, x],
            numpy.ones((nijt, )) * sfth, numpy.ones((nijt, )) * sfrv, theta[:, x],
            rm[:krr, :, x], state['u'][:, x], state['v'][:, x], state['tke'][:, x],
            sv[:, :, x], pthl_up[:, x], prt_up[:, x], prv_up[:, x], prc_up[:, x],
            pri_up[:, x], pu_up[:, x], pv_up[:, x], ptke_up[:, x], pthv_up[:, x],
            pw_up[:, x], pfrac_up[:, x], pemf[:, x], ptaufunc[:, x],
            self.dx, self.dy, PRSVS=svs[:, :, x], KBUDGETS=self._kbudgets)
        result = [array[..., 0] for array in result]
        (du_mf, dv_mf, dtke_mf, dthl_mf, drt_mf, dsv_mf, sigs_mf,
         state['rc_MF'], state['ri_MF'], state['CF_MF'], state['HLC_HRC_MF'],
         state['HLC_HCF_MF'], state['HLI_HRI_MF'], state['HLI_HCF_MF'],
         state['WEIGHT_MF_CLOUD'],
         flxzthvmf, _, _, flxzumf, flxzvmf, _) = result[:21]
        return (du_mf, dv_mf, dtke_mf, dthl_mf, drt_mf, dsv_mf, sigs_mf, flxzthvmf, flxzumf,
                flxzvmf)

    def _turb(self, state, timestep, rmix, rsrc, theta, us, vs, ws, thetas, svs, tkes, sv,
              src, rhodj, pressure, dzm, z_flux, sfth, sfrv, sfu, sfv, flxzthvmf, flxzumf,
              flxzvmf):
        """
        Turbulence (TURB)
        :param state: state dictionary (u, v, w, tke and Zs are used)
        :param timestep: timestep (s)
        :param rmix: list of the 7 mixing ratios (rv, rc, rr, ri, rs, rg, rh)
        :param rsrc: list of the 7 mixing ratio sources (rvs, rcs, rrs, ris, rss, rgs, rhs)
        :param theta: potential temperature
        :param us, vs, ws, thetas, svs, tkes: sources of wind, potential temperature, scalar
                                              variables (number of variables, levels) and TKE
        :param sv: scalar variables (number of variables, levels)
        :param src: second-order flux s'r'c/2Sigma_s2
        :param rhodj, pressure: dry density times volume, pressure
        :param dzm, z_flux: distances between consecutive mass levels (on the flux levels, see
                            _mass_level_distances) and altitudes of the flux levels
        :param sfth, sfrv, sfu, sfv: surface fluxes of potential temperature, of vapour mixing
                                     ratio and of momentum
        :param flxzthvmf, flxzumf, flxzvmf: fluxes computed by the mass-flux scheme
        :return: (us, vs, ws, thetas, prs, svs, tkes, sigs_turb, dthetal_turb, drt_turb):
                 updated sources (prs: array of the krr mixing ratio sources), subgrid standard
                 deviation of s and tendencies of the liquid potential temperature and of the
                 total mixing ratio
        """
        krr = self.krr
        ksv = len(self.scalar_variables)
        nijt, nkt = 1, len(pressure)
        rv = rmix[0]
        sfsv = numpy.zeros((ksv, ))
        hlbcx = hlbcy = numpy.array(['cycl', 'cycl'], dtype=('S', 4))
        kgradientsleo, kgradientsgog, khalo, ksplit = 0, 0, 1, 1
        ocloudmodiflm = False
        ksv_lgbeg, ksv_lgend = 0, 0
        # indexes (from 1) of the LIMA concentrations of precipitating species (0 if absent)
        ksv_lima_nr, ksv_lima_ns, ksv_lima_ng, ksv_lima_nh = (
            self.scalar_variables.index('lima_' + name) + 1
            if 'lima_' + name in self.scalar_variables else 0
            for name in ('NR', 'NS', 'NG', 'NH'))
        o2d, onomixlg, oflat, ocouples = False, False, False, False
        oblowsnow, oibm, oflyer, ocompute_src = False, False, True, True
        rsnow = 1.
        oocean, odeepoc, odiag_in_run = False, False, False
        hturblen_cl, helec = 'DELT', 'NONE'
        dxx = dyy = dzx = dzy = numpy.ndarray((nkt, ))
        dircosxw = dircosyw = dircoszw = cosslope = 1.
        sinslope = 0.
        hgradleo = numpy.ndarray((kgradientsleo, nkt))
        hgradgog = numpy.ndarray((kgradientsgog, nkt))
        lengthm, lengthh = numpy.zeros((nkt, )), numpy.zeros((nkt, ))
        mfmoist = numpy.zeros((nkt, ))
        cei = numpy.zeros((nkt, ))
        cei_min, cei_max = 0.001E-06, 0.01E-06
        coef_ampl_sat = 5.
        bl_depth, sbl_depth = 0., 0.
        prm = numpy.array(rmix)
        prs = numpy.array(rsrc)
        thvref = theta * (1 + rv * self.cst.Rv / self.cst.Rd) / (1 + prm.sum(axis=0))
        nvext_turb = self._NVEXT_TURB
        krrl = 2
        krri = 3 if krr == 6 else 4
        psea_ucu = psea_vcu = 0.

        def x(array, reverse=False):
            """Extend vertical dimension and add horizontal one"""
            if not reverse:
                try:
                    len(array)
                    if len(array.shape) == 1:
                        new = numpy.ndarray((array.shape[0] + 2, ))
                        new[1:-1] = array
                        new[0] = new[1]
                        new[-1] = new[-2]
                        return new[:, numpy.newaxis]
                    if len(array.shape) == 2:
                        new = numpy.ndarray((array.shape[0], array.shape[1] + 2))
                        new[:, 1:-1] = array
                        new[:, 0] = new[:, 1]
                        new[:, -1] = new[:, -2]
                        return new[:, :, numpy.newaxis]
                except TypeError:
                    return numpy.ones((nijt, )) * array
                raise ValueError(type(array), str(array))
            else:
                if len(array.shape) == 3:
                    return array[:, 1:-1, 0]
                if len(array.shape) == 2:
                    return array[1:-1, 0]

        us = us * rhodj
        vs = vs * rhodj
        ws = ws * rhodj
        thetas = thetas * rhodj
        tkes = tkes * rhodj
        prs = prs * rhodj[numpy.newaxis, :]
        svs = svs * rhodj
        if self.grid.ascending:
            z_flux_trunc = z_flux[:-1]
        else:
            z_flux_trunc = z_flux[1:]

        result = self._pyphyex.PYTURB(
            nijt, nkt + 2 * nvext_turb, 1 if self.grid.ascending else -1, nvext_turb,
            krr, krrl, krri, hlbcx, hlbcy, kgradientsleo, kgradientsgog,
            khalo, ksplit, ocloudmodiflm, ksv, ksv_lgbeg, ksv_lgend,
            ksv_lima_nr, ksv_lima_ns, ksv_lima_ng, ksv_lima_nh,
            o2d, onomixlg, oflat, ocouples, oblowsnow, oibm, oflyer,
            ocompute_src, rsnow, oocean, odeepoc, odiag_in_run,
            hturblen_cl, self.full_phyex_namel['PHYEX']['CMICRO'], helec, timestep, 999,
            x(dxx), x(dyy), x(dzm), x(dzx), x(dzy), x(z_flux_trunc),
            x(dircosxw), x(dircosyw), x(dircoszw), x(cosslope), x(sinslope),
            x(rhodj), x(thvref), x(hgradleo), x(hgradgog), x(state['Zs']),
            x(sfth), x(sfrv), sfsv[:, numpy.newaxis], x(sfu), x(sfv),
            x(psea_ucu), x(psea_vcu),
            x(pressure), x(state['u']), x(state['v']), x(state['w']),
            x(state['tke']), x(sv), x(src), x(lengthm), x(lengthh), x(mfmoist),
            x(bl_depth), x(sbl_depth), x(cei), cei_min, cei_max, coef_ampl_sat,
            x(theta), x(prm[:krr, ...]), x(us), x(vs), x(ws), x(thetas),
            x(prs[:krr, ...]), x(svs), x(tkes),
            x(flxzthvmf), x(flxzumf), x(flxzvmf),
            self._kbudgets, missingOUT=['PEDR', 'PLEM', 'PDPMF', 'PTPMF',
            'PTR', 'PDISS', 'PIBM_XMUT', 'PCURRENT_TKE_DISS'])

        result = [x(array, reverse=True) for array in result]
        (_, _, _, _, us, vs, ws, thetas, prs, svs, tkes, sigs_turb, _,
         _, _, _, _, _, _, _, _, dthetal_turb,
         _, drv_turb, drc_turb, dri_turb, _) = result

        us = us / rhodj
        vs = vs / rhodj
        ws = ws / rhodj
        thetas = thetas / rhodj
        tkes = tkes / rhodj
        dthetal_turb = dthetal_turb / rhodj
        drv_turb = drv_turb / rhodj
        drc_turb = drc_turb / rhodj
        dri_turb = dri_turb / rhodj
        prs = prs / rhodj[numpy.newaxis, :]
        svs = svs / rhodj
        return (us, vs, ws, thetas, prs, svs, tkes, sigs_turb, dthetal_turb,
                drv_turb, drc_turb, dri_turb)

    def _microphysics(self, state, timestep, rmix, rsrc, theta, thetas, sv, svs, rhodref,
                      rhodj, exner, pressure, dzz, dthrad, w_act, hlc_hrc, hlc_hcf, hli_hri,
                      hli_hcf):
        """
        Microphysics (LIMA or RAIN_ICE)
        :param state: state dictionary (ni, CF and sigs are used; ni, and CF, ICEFR and PRCFR
                      with LIMA, are updated)
        :param timestep: timestep (s)
        :param rmix: list of the 7 mixing ratios (rv, rc, rr, ri, rs, rg, rh)
        :param rsrc: list of the 7 mixing ratio sources (rvs, rcs, rrs, ris, rss, rgs, rhs)
        :param theta, thetas: potential temperature and its source
        :param sv, svs: scalar variables and their sources (number of variables, levels)
        :param rhodref, rhodj, exner, pressure: dry density, dry density times volume, Exner
                                                function, pressure
        :param dzz: layer thicknesses
        :param dthrad: radiative tendency (LIMA only)
        :param w_act: vertical velocity used for the activation (LIMA only)
        :param hlc_hrc, hlc_hcf, hli_hri, hli_hcf: subgrid cloud (high/low content) variables
        :return: (thetas, prs, svs, hlc_hrc, hlc_hcf, hli_hri, hli_hcf), prs being the array
                 of the krr mixing ratio sources (number of variables, levels)
        """
        krr = self.krr
        ksv = len(self.scalar_variables)
        nijt, nkt = 1, len(pressure)
        lima = self.full_phyex_namel['PHYEX']['CMICRO'] == 'LIMA'
        empty_soa = numpy.zeros((0, nkt, nijt))  # no secondary organic aerosols
        x = numpy.newaxis

        prm = numpy.array([r[:, x] for r in rmix[:krr]])
        prs = numpy.array([r[:, x] for r in rsrc[:krr]])
        dummy = rsrc[3].copy() * 0.

        if lima:
            # reference virtual potential temperature at the first level
            klevgrd = 0 if self.grid.ascending else -1
            rall = sum(r[klevgrd] for r in rmix)
            thvrefzikb = theta[klevgrd] * (1. + rmix[0][klevgrd] * self.cst.Rv / self.cst.Rd) / \
                (1. + rall)
            result = self._pyphyex.PYLIMA(
                ksv, nijt, nkt, 1 if self.grid.ascending else -1, 0,
                self.full_phyex_namel['PHYEX']['CACTCCN'], self._kbudgets, krr, timestep,
                False, rhodref[:, x], exner[:, x], dzz[:, x], thvrefzikb, rhodj[:, x],
                pressure[:, x], 0, 0, 0, False, False, False, dthrad[:, x],
                theta[:, x], prm, sv[:, :, x], state['ni'][:, x], w_act[:, x],
                sv[:, :, x].copy(), empty_soa, empty_soa,
                thetas[:, x], prs, svs[:, :, x],
                state['CF'][:, x], state['ICEFR'][:, x], state['PRCFR'][:, x],
                PHLC_HCF=hlc_hcf[:, x], PHLC_HRC=hlc_hrc[:, x],
                PHLI_HCF=hli_hcf[:, x], PHLI_HRI=hli_hri[:, x])
            (state['ni'], _, thetas, prs, svs, _, _, _, _, _, _, _, _,
             cldfr, icefr, prcfr, _, hlc_hcf, hlc_hrc, hli_hcf, hli_hri) = result
            state['CF'], state['ICEFR'], state['PRCFR'] = \
                cldfr[:, 0], icefr[:, 0], prcfr[:, 0]
            svs = svs[:, :, 0]
        else:
            result = self._pyphyex.PYRAIN_ICE(
                nijt, nkt, 1 if self.grid.ascending else -1, 0, False, False,
                MISSING, timestep, krr, exner[:, x], dzz[:, x], rhodj[:, x],
                rhodref[:, x], exner[:, x], pressure[:, x], state['ni'][:, x],
                state['CF'][:, x],
                dummy[:, x], dummy[:, x], dummy[:, x], dummy[:, x],
                hlc_hrc[:, x], hlc_hcf[:, x], hli_hri[:, x], hli_hcf[:, x],
                theta[:, x], prm, thetas[:, x], prs, state['sigs'][:, x],
                self._kbudgets, MISSING, MISSING, MISSING, MISSING, MISSING, MISSING,
                MISSING, MISSING, MISSING, MISSING, MISSING, MISSING, MISSING, MISSING,
                MISSING, MISSING, MISSING, MISSING, MISSING,
                MISSING, MISSING)

            (state['ni'], hlc_hrc, hlc_hcf, hli_hri, hli_hcf,
             thetas, prs, _, _, _, _, _, _, _, _, _, ) = result
        state['ni'] = state['ni'][:, 0]
        return (thetas[:, 0], prs[:, :, 0], svs, hlc_hrc[:, 0], hlc_hcf[:, 0], hli_hri[:, 0],
                hli_hcf[:, 0])

    def read_budgets(self, state, scheme, nijt, nkt, rhodj, nvext=0):
        """
        Read (and reset) the budgets stored by the PHYEX library and put them in the state
        :param state: state dictionary to fill with the bu_<scheme>_<variable>_<process>
                      variables (tendencies in s-1, e.g. K s-1 for TH which is a potential
                      temperature budget, kg kg-1 s-1 for mixing ratios)
        :param scheme: name of the scheme (used in the variable names)
        :param nijt, nkt: dimensions used in the call to the scheme
        :param rhodj: rhodj (dry density times volume), the budgets are divided by this field
        :param nvext: number of extra levels added at both ends of the column for the call
        """
        if not self.budgets:
            return
        nbud = self._pyphyex.PYBUDGET_OFFLINE_GET_SIZE()
        if nbud == 0:
            return
        kbudget, names = self._pyphyex.PYBUDGET_OFFLINE_GET_NAMES(nbud)
        tend = self._pyphyex.PYBUDGET_OFFLINE_GET(nijt, nkt, nbud)  # shape (nbud, nkt, nijt)
        for ibud in range(nbud):
            key = f'bu_{scheme}_{self.BUDGET_VARIABLES[kbudget[ibud] - 1]}_{names[ibud].strip()}'
            self.budget_add(state, key, tend[ibud, nvext:nkt - nvext, 0] / rhodj)

    def finalize(self):
        """Close PHYEX resources"""
        super().finalize()
        if self._pyphyex is not None:
            self._pyphyex.close()
        if self._pyecrad is not None:
            self._pyecrad.close()


class PhysicsArome(PHYEX):
    """
    Implementation of a PHYEX timestep using the AROME way
    This class is not intended to be used directly
    """

    def step(self, state, timestep, timestep_number):
        """Advance the state by one PHYEX timestep"""

        # Minimum value for TKE
        if self.tkemin is not None:
            before = self.budget_fields(state)
            state['tke'] = numpy.maximum(self.tkemin, state['tke'])
            self.budget_record(state, before, 'driver', 'TKEMIN', ['tke'], timestep)

        # Save initial state and control
        state0 = {k: v.copy() for (k, v) in state.items()}

        # Preparation: grid and other dimensions
        pressure = self.grid.get_pressure('MASS', state, self.prognostic_variables)
        z_mass = self.grid.get_altitude('MASS', state, self.prognostic_variables)
        z_flux = self.grid.get_altitude('FLUX', state, self.prognostic_variables)
        if self.grid.ascending:
            dzz = numpy.diff(z_flux)
            if dzz[-1] == numpy.inf:
                dzz[-1] = dzz[-2]
        else:
            dzz = -numpy.diff(z_flux)
            if dzz[0] == numpy.inf:
                dzz[0] = dzz[1]
        nijt = 1
        nkt = len(pressure)
        cmicro = self.full_phyex_namel['PHYEX']['CMICRO']
        if cmicro not in ('ICE3', 'ICE4', 'LIMA'):
            raise Phyex1DError('Unknown microphysics scheme')
        krr = self.krr
        lima = cmicro == 'LIMA'
        ksv = len(self.scalar_variables)

        # Preparation: conversions
        exner = (pressure / 1.E5) ** (self.cst.Rd / self.cst.Cpd)
        if 'T' in self.prognostic_variables:
            theta = state['T'] / exner
            temperature = state['T']
        else:
            theta = state['Theta']
            temperature = exner * theta
        if 'qv' in self.prognostic_variables:
            qdm = 1.
            for var in ('qv', 'qc', 'qr', 'qi', 'qs', 'qg', 'qh'):
                qdm -= state[var]
            gas_constant = self.cst.Rd + state['qv'] * (self.cst.Rv - self.cst.Rd)
            for var in ('qc', 'qr', 'qi', 'qs', 'qg', 'qh'):
                gas_constant += - state[var] * self.cst.Rd
            rho = pressure / (gas_constant * temperature)
            rhodref = rho * qdm
            rv = state['qv'] / qdm
            rc = state['qc'] / qdm
            rr = state['qr'] / qdm
            ri = state['qi'] / qdm
            rs = state['qs'] / qdm
            rg = state['qg'] / qdm
            rh = state['qh'] / qdm
        else:
            qdm = 1.
            for var in ('rv', 'rc', 'rr', 'ri', 'rs', 'rg', 'rh'):
                qdm += state[var]
            qdm = 1. / qdm
            rv = state['rv']
            rc = state['rc']
            rr = state['rr']
            ri = state['ri']
            rs = state['rs']
            rg = state['rg']
            rh = state['rh']
            div = 1 + state['rv']
            for var in ('rc', 'rr', 'ri', 'rs', 'rg', 'rh'):
                if var in self.prognostic_variables:
                    div += state[var]
            gas_constant = (self.cst.Rd + state['rv'] * self.cst.Rv) / div
            rho = pressure / (gas_constant * temperature)
            rhodref = pressure / ((self.cst.Rd + rv * self.cst.Rv) * theta * exner)

        # Preparation: derived fields
        rhodj = dzz * rho

        # Preparation: tendencies
        us = state['u'] / timestep
        vs = state['v'] / timestep
        ws = state['w'] / timestep
        tkes = state['tke'] / timestep
        rvs = rv / timestep
        rcs = rc / timestep
        rrs = rr / timestep
        ris = ri / timestep
        rss = rs / timestep
        rgs = rg / timestep
        rhs = rh / timestep
        thetas = theta / timestep
        if 'qv' in self.prognostic_variables:
            dqv = numpy.zeros((nkt, ))
            dqc = numpy.zeros((nkt, ))
            dqr = numpy.zeros((nkt, ))
            dqi = numpy.zeros((nkt, ))
            dqs = numpy.zeros((nkt, ))
            dqg = numpy.zeros((nkt, ))
            dqh = numpy.zeros((nkt, ))
        if 'T' in self.prognostic_variables:
            dtemperature = numpy.zeros((nkt, ))

        # Preparation: misc fields
        sigqsat = numpy.ones((nijt, )) * self.full_phyex_namel['NAM_NEBn']['VSIGQSAT']
        mfconv = numpy.zeros((nkt, ))
        sv = numpy.array([state[var] for var in self.scalar_variables]).reshape((ksv, nkt))
        svs = sv / timestep
        dthrad = numpy.zeros((nkt, ))  # radiative tendency (not used by LIMA in the 1D model)
        if lima:
            w_act = self._lima_activation_velocity(state, timestep * timestep_number, z_mass,
                                                   pressure)

        ##################################################################
        ##################################################################
        #                       ADJUSTMENT
        ##################################################################
        ##################################################################
        if self.full_phyex_namel['PHYEX']['CMICRO'] == 'NONE':
            src = numpy.zeros((nkt, ))
        elif cmicro in ('ICE3', 'ICE4', 'LIMA'):
            if 'qv' in self.prognostic_variables:
                rvsin = rvs.copy()
                rcsin = rcs.copy()
                risin = ris.copy()
                if lima:
                    rrsin, rssin, rgsin, rhsin = rrs.copy(), rss.copy(), rgs.copy(), rhs.copy()
            if 'T' in self.prognostic_variables:
                thsin = thetas.copy()
            ((rvs, rcs, rrs, ris, rss, rgs, rhs), thetas, src, hlc_hrc, hlc_hcf, hli_hri,
             hli_hcf, sv, svs) = self._adjustment(
                state, timestep, [rv, rc, rr, ri, rs, rg, rh], [rvs, rcs, rrs, ris, rss, rgs, rhs],
                theta, thetas, sv, svs, rhodref, rhodj, exner, pressure, z_mass, sigqsat, mfconv,
                dthrad, w_act if lima else None)
            self.read_budgets(state, 'adjust', nijt, nkt, rhodj)
            theta = thetas * timestep
            temperature = theta * exner
            rv = rvs * timestep
            rc = rcs * timestep
            ri = ris * timestep
            if lima:
                rr, rs, rg, rh = rrs * timestep, rss * timestep, rgs * timestep, rhs * timestep

            if 'qv' in self.prognostic_variables:
                qv = rv * qdm
                qc = rc * qdm
                qr = rr * qdm
                qi = ri * qdm
                qs = rs * qdm
                qg = rg * qdm
                qh = rh * qdm
                gas_constant = self.cst.Rd + state['qv'] * (self.cst.Rv - self.cst.Rd)
                for var in ('qc', 'qr', 'qi', 'qs', 'qg', 'qh'):
                    if var in self.prognostic_variables:
                        gas_constant += - state[var] * self.cst.Rd
                rho = pressure / (gas_constant * temperature)
                rhodref = rho * qdm
                dqv += (rvs - rvsin) * qdm
                dqc += (rcs - rcsin) * qdm
                dqi += (ris - risin) * qdm
                if lima:
                    dqr += (rrs - rrsin) * qdm
                    dqs += (rss - rssin) * qdm
                    dqg += (rgs - rgsin) * qdm
                    dqh += (rhs - rhsin) * qdm
            else:
                div = 1. + state['rv']
                for var in ('rc', 'rr', 'ri', 'rs', 'rg', 'rh'):
                    if var in self.prognostic_variables:
                        div += state[var]
                gas_constant = (self.cst.Rd + state['rv'] * self.cst.Rv) / div
                rho = pressure / (gas_constant * temperature)
                rhodref = pressure / ((self.cst.Rd + rv * self.cst.Rv) * theta * exner)

            if 'T' in self.prognostic_variables:
                dtemperature += (thetas - thsin) * exner

            # Update state to be able to recompute pressure and altitude
            if 'qv' in self.prognostic_variables:
                state['qv'] = state0['qv'] + dqv * timestep
                state['qc'] = state0['qc'] + dqc * timestep
                state['qr'] = state0['qr'] + dqr * timestep
                state['qi'] = state0['qi'] + dqi * timestep
                state['qs'] = state0['qs'] + dqs * timestep
                state['qg'] = state0['qg'] + dqg * timestep
                state['qh'] = state0['qh'] + dqh * timestep
            else:
                state['rv'] = rvs * timestep
                state['rc'] = rcs * timestep
                state['rr'] = rrs * timestep
                state['ri'] = ris * timestep
                state['rs'] = rss * timestep
                state['rg'] = rgs * timestep
                state['rh'] = rhs * timestep
            if 'T' in self.prognostic_variables:
                state['T'] = state0['T'] + dtemperature * timestep
            else:
                state['Theta'] = thetas * timestep
            pressure = self.grid.get_pressure('MASS', state, self.prognostic_variables)
            z_mass = self.grid.get_altitude('MASS', state, self.prognostic_variables)
            z_flux = self.grid.get_altitude('FLUX', state, self.prognostic_variables)
            if self.grid.ascending:
                dzz = numpy.diff(z_flux)
                if dzz[-1] == numpy.inf:
                    dzz[-1] = dzz[-2]
            else:
                dzz = -numpy.diff(z_flux)
                if dzz[0] == numpy.inf:
                    dzz[0] = dzz[1]
        else:
            raise Phyex1DError('Wrong CMICRO scheme choice for adjustment')

        ##################################################################
        ##################################################################
        #                       RADIATION
        ##################################################################
        ##################################################################
        if self.case.radiation == 'on':
            if self.full_phyex_namel['PHYEX']['RAD'] == 'NONE':
                pass
            elif self.full_phyex_namel['PHYEX']['RAD'] == 'ECRAD':
                result = self._ecrad(state, timestep, timestep_number, temperature, rv, rc,
                                     ri, qdm)
                order = -1 if self.grid.ascending else 1
                result = {k: v[0, ::order] if len(v.shape) == 2 else v
                          for (k, v) in result.items()}
                for var in ('lw_up', 'lw_dn', 'sw_up', 'sw_dn'):
                    state[var] = result[var]
                cp = qdm * (self.cst.Cpd +
                            self.cst.Cpv * rv +
                            self.cst.Cl * (rc + rr) +
                            self.cst.Ci * (ri + rs + rg + rh))
                dt_rad_lw = -numpy.diff((state['lw_dn'] - state['lw_up'])[::order])[::order] / \
                    (rho * cp * dzz)
                dt_rad_sw = -numpy.diff((state['sw_dn'] - state['sw_up'])[::order])[::order] / \
                    (rho * cp * dzz)
                state['dt_rad_lw'] = dt_rad_lw
                state['dt_rad_sw'] = dt_rad_sw
                if self.budgets:
                    self.budget_add(state, 'bu_rad_TH_LW', dt_rad_lw / exner)
                    self.budget_add(state, 'bu_rad_TH_SW', dt_rad_sw / exner)
                if 'T' in self.prognostic_variables:
                    dtemperature += dt_rad_lw + dt_rad_sw
                else:
                    thetas += (dt_rad_lw + dt_rad_sw) / exner
            else:
                raise Phyex1DError('Wrong RAD scheme choice')

        ##################################################################
        ##################################################################
        #                       SURFACE
        ##################################################################
        ##################################################################
        klevgrd = 0 if self.grid.ascending else -1
        zgrd = z_mass[klevgrd] - state.get('Zs', 0.)  # height of the first level above the surface
        # temperature and specific humidity (needed by the surface schemes) at the first level
        if 'T' in self.prognostic_variables:
            t_grd = state['T'][klevgrd]
        else:
            t_grd = state['Theta'][klevgrd] * exner[klevgrd]
        if 'qv' in self.prognostic_variables:
            qv_grd = state['qv'][klevgrd]
        else:
            qv_grd = state['rv'][klevgrd] * qdm[klevgrd]
        # Fluxes that must be computed by the surface scheme (the others are prescribed by the
        # case or computed by the driver)
        need_heat = self.case.surface_forcing_temp in ('none', 'ts')
        need_moisture = self.case.surface_forcing_moisture in ('none', 'beta', 'mrsos')
        need_momentum = self.case.surface_forcing_wind in ('none', )
        need_scheme = need_heat or need_moisture or need_momentum

        def ustar2fluxes(ustar, u, v):
            """
            Convert ustar into momentum fluxes
            :param ustar: ustar value
            :param u, v: wind components
            :return: w'u', w'v'
            """
            alpha = numpy.arctan2(v, u)
            return - ustar**2 * numpy.cos(alpha), - ustar**2 * numpy.sin(alpha)

        surface_temperature = state['Ts'] if 'Ts' in state else t_grd
        if surface_temperature > self.cst.Tt:
            latent_heat = self.cst.LvTt - (self.cst.Cpv - self.cst.Cl) * \
                (surface_temperature - self.cst.Tt)
        else:
            latent_heat = self.cst.LsTt - (self.cst.Cpv - self.cst.Ci) * \
                (surface_temperature - self.cst.Tt)

        # Surface schemes output must be: sshf (W m-2) and swf (kg m-2 s-1)
        sshf_scheme = None
        swf_scheme = None
        sfu_scheme = None
        sfv_scheme = None
        if self.full_phyex_namel['PHYEX']['SURFACE'] == 'NONE':
            # numpy values (and not python floats) because they can be put in the state
            sshf_scheme = numpy.float64(0.)
            swf_scheme = numpy.float64(0.)
            sfu_scheme = numpy.float64(0.)
            sfv_scheme = numpy.float64(0.)
        elif not need_scheme:
            pass
        elif self.full_phyex_namel['PHYEX']['SURFACE'] == 'WASP':
            # WASP computes the three fluxes; only the fluxes that are needed are used (see below)
            sshf_scheme, swf_scheme, ustar = self._wasp_surface_fluxes(
                state, t_grd, qv_grd, exner[klevgrd], rho[klevgrd],
                state['u'][klevgrd], state['v'][klevgrd], zgrd)
            sfu_scheme, sfv_scheme = ustar2fluxes(ustar, state['u'][klevgrd],
                                                   state['v'][klevgrd])
        elif self.full_phyex_namel['PHYEX']['SURFACE'] == 'BETA':
            sshf_scheme, swf_scheme, ustar = self._beta_surface_fluxes(
                state, timestep * timestep_number, t_grd, qv_grd, rho[klevgrd],
                state['u'][klevgrd], state['v'][klevgrd], zgrd)
            sfu_scheme, sfv_scheme = ustar2fluxes(ustar, state['u'][klevgrd],
                                                   state['v'][klevgrd])
        else:
            raise Phyex1DError('Wrong SURFACE scheme choice')

        if self.case.surface_forcing_temp == 'none':
            if sshf_scheme is None:
                raise Phyex1DError("Surface scheme didn't compute sshf")
            sshf = sshf_scheme
        elif self.case.surface_forcing_temp == 'kinematic':
            raise NotImplementedError('surface_forcing_temp=kinematic')
        elif self.case.surface_forcing_temp == 'surface_flux':
            sshf = state['sshf']
        elif self.case.surface_forcing_temp == 'ts':
            sshf = sshf_scheme
        else:
            raise Phyex1DError('Wrong surface_forcing_temp option')

        if self.case.surface_forcing_moisture == 'none':
            if swf_scheme is None:
                raise Phyex1DError("Surface scheme didn't compute swf")
            swf = swf_scheme
        elif self.case.surface_forcing_moisture == 'kinematic':
            raise NotImplementedError('surface_forcing_moisture=kinematic')
        elif self.case.surface_forcing_moisture == 'surface_flux':
            # W m-2 --> kg m-2 s-1
            swf = state['slhf'] / latent_heat
        elif self.case.surface_forcing_moisture == 'beta':
            if swf_scheme is None:
                raise Phyex1DError("Surface scheme didn't compute swf")
            swf = swf_scheme
        elif self.case.surface_forcing_moisture == 'mrsos':
            raise NotImplementedError('surface_forcing_moisture=mrsos')
        else:
            raise Phyex1DError('Wrong surface_forcing_moisture option')


        # The turbulence scheme waits for w'r' and w'th'
        # for the water flux, we want w'r' (division by rhod) and not w'q' (division by rho)
        sfrv = swf / rhodref[0 if self.grid.ascending else -1]  # kg m-2 s-1 --> kg/kg m s-1
        cp = qdm * (self.cst.Cpd + self.cst.Cpv * rv + self.cst.Cl * (rc + rr) +
                    self.cst.Ci * (ri + rs + rg + rh))
        sfth = sshf / (self.cst.Cpd * rho[0 if self.grid.ascending else -1])  # W m-2 --> K m s-1

        # Momentum fluxes (after the heat and moisture fluxes, used by the stability correction)
        if self.case.surface_forcing_wind == 'none':
            sfu = sfu_scheme
            sfv = sfv_scheme
        elif self.case.surface_forcing_wind == 'z0':
            windgrd = numpy.sqrt(state['u'][klevgrd]**2 + state['v'][klevgrd]**2)
            if self.full_phyex_namel['PHYEX']['LSTAB']:
                ustar = beta_surface.mo_ustar(float(windgrd), float(zgrd),
                                              float(state['z0']), float(sfth), float(sfrv),
                                              float(theta[klevgrd]), float(rv[klevgrd]))
            else:
                ustar = windgrd * self.cst.Karman / numpy.log(zgrd / state['z0'])
            sfu, sfv = ustar2fluxes(ustar, state['u'][klevgrd], state['v'][klevgrd])
        elif self.case.surface_forcing_wind == 'ustar':
            sfu, sfv = ustar2fluxes(state['ustar'], state['u'][klevgrd], state['v'][klevgrd])
        else:
            raise Phyex1DError('Wrong surface_forcing_wind option')

        state['sfrv'] = sfrv  # kg/kg m s-1 (w'r' mixing ratio)
        state['swf'] = swf  # kg m-2 s-1
        state['slhf'] = swf * latent_heat  # W m-2 using Lv or Ls depending on temperature °C sign
        state['sfth'] = sfth  # K m s-1 (w'th' theta)
        state['sshf'] = sshf  # W m-2

        # Distances between mass levels (PDZZ metric coefficient of the shallow convection and of
        # the turbulence; the layer thicknesses dzz are used by the other schemes)
        dzm = self._mass_level_distances(z_mass, z_flux)

        ##################################################################
        ##################################################################
        #                       SHALLOW CONVECTION
        ##################################################################
        ##################################################################
        if self.full_phyex_namel['PHYEX']['CSCONV'] == 'NONE':
            flxzthvmf = flxzumf = flxzvmf = sigs_mf = numpy.zeros((nkt, ))
        elif self.full_phyex_namel['PHYEX']['CSCONV'] == 'EDKF':
            (du_mf, dv_mf, dtke_mf, dthl_mf, drt_mf, dsv_mf, sigs_mf,
             flxzthvmf, flxzumf, flxzvmf) = self._shallow(
                state, timestep, [rv, rc, rr, ri, rs, rg, rh], theta, sv, svs, rhodj, rhodref,
                pressure, exner, dzm, z_flux, sfth, sfrv)
            self.read_budgets(state, 'shallow', nijt, nkt, rhodj)
            us += du_mf
            vs += dv_mf
            tkes += dtke_mf
            svs += dsv_mf
            if 'Theta' in self.prognostic_variables:
                thetas += dthl_mf
            else:
                dtemperature += dthl_mf * exner
            if 'rv' in self.prognostic_variables:
                rvs += drt_mf
            else:
                dqv += drt_mf * qdm
        else:
            raise Phyex1DError('Wrong CSCONV scheme choice')

        ##################################################################
        ##################################################################
        #                       TURBULENCE
        ##################################################################
        ##################################################################
        if self.full_phyex_namel['PHYEX']['CTURB'] == 'NONE':
            pass
        elif self.full_phyex_namel['PHYEX']['CTURB'] == 'TKEL':
            (us, vs, ws, thetas, prs, svs, tkes, sigs_turb, dthetal_turb,
             drv_turb, drc_turb, dri_turb) = self._turb(
                state, timestep, [rv, rc, rr, ri, rs, rg, rh], [rvs, rcs, rrs, ris, rss, rgs, rhs],
                theta, us, vs, ws, thetas, svs, tkes, sv, src, rhodj, pressure, dzm, z_flux,
                sfth, sfrv, sfu, sfv, flxzthvmf, flxzumf, flxzvmf)
            self.read_budgets(state, 'turb', nijt, nkt + 2 * self._NVEXT_TURB, rhodj,
                              self._NVEXT_TURB)

            if 'T' in self.prognostic_variables:
                dtemperature += dthetal_turb * exner
            if 'qv' in self.prognostic_variables:
                dqv += drv_turb * qdm
                dqc += drc_turb * qdm
                dqi += dri_turb * qdm
            else:
                rvs = prs[0]
                rcs = prs[1]
                rrs = prs[2]
                ris = prs[3]
                rss = prs[4]
                rgs = prs[5]
                if krr == 7:
                    rhs = prs[6]
            state['sigs'] = numpy.sqrt(sigs_mf**2 + sigs_turb**2)
        else:
            raise Phyex1DError('Wrong CTURB scheme choice')

        ##################################################################
        ##################################################################
        #                       MICROPHYSICS
        ##################################################################
        ##################################################################
        if self.full_phyex_namel['PHYEX']['CMICRO'] == 'NONE':
            pass
        elif cmicro in ('ICE3', 'ICE4', 'LIMA'):
            if 'qv' in self.prognostic_variables:
                rvsin = rvs.copy()
                rcsin = rcs.copy()
                rrsin = rrs.copy()
                risin = ris.copy()
                rssin = rss.copy()
                rgsin = rgs.copy()
                rhsin = rhs.copy()
            if 'T' in self.prognostic_variables:
                thsin = thetas.copy()

            (thetas, prs, svs, hlc_hrc, hlc_hcf, hli_hri, hli_hcf) = self._microphysics(
                state, timestep, [rv, rc, rr, ri, rs, rg, rh], [rvs, rcs, rrs, ris, rss, rgs, rhs],
                theta, thetas, sv, svs, rhodref, rhodj, exner, pressure, dzz, dthrad,
                w_act if lima else None, hlc_hrc, hlc_hcf, hli_hri, hli_hcf)
            self.read_budgets(state, 'micro', nijt, nkt, rhodj)

            rvs = prs[0]
            rcs = prs[1]
            rrs = prs[2]
            ris = prs[3]
            rss = prs[4]
            rgs = prs[5]
            if krr == 7:
                rhs = prs[6]

            if 'qv' in self.prognostic_variables:
                dqv += (prs[0] - rvsin) * qdm
                dqc += (prs[1] - rcsin) * qdm
                dqr += (prs[2] - rrsin) * qdm
                dqi += (prs[3] - risin) * qdm
                dqs += (prs[4] - rssin) * qdm
                dqg += (prs[5] - rgsin) * qdm
                if krr == 7:
                    dqh += (prs[6] - rhsin) * qdm

            if 'T' in self.prognostic_variables:
                dtemperature += (thetas - thsin) * exner
        else:
            raise Phyex1DError('Wrong CMICRO scheme choice for microphysics')

        ##################################################################
        ##################################################################
        #                       NEW VALUES
        ##################################################################
        ##################################################################
        if 'qv' in self.prognostic_variables:
            state['qv'] = state0['qv'] + dqv * timestep
            state['qc'] = state0['qc'] + dqc * timestep
            state['qr'] = state0['qr'] + dqr * timestep
            state['qi'] = state0['qi'] + dqi * timestep
            state['qs'] = state0['qs'] + dqs * timestep
            state['qg'] = state0['qg'] + dqg * timestep
            state['qh'] = state0['qh'] + dqh * timestep
        else:
            state['rv'] = rvs * timestep
            state['rc'] = rcs * timestep
            state['rr'] = rrs * timestep
            state['ri'] = ris * timestep
            state['rs'] = rss * timestep
            state['rg'] = rgs * timestep
            state['rh'] = rhs * timestep
        if 'T' in self.prognostic_variables:
            state['T'] = state0['T'] + dtemperature * timestep
        else:
            state['Theta'] = thetas * timestep
        state['u'] = us * timestep
        state['v'] = vs * timestep
        state['tke'] = tkes * timestep
        for ivar, var in enumerate(self.scalar_variables):
            state[var] = svs[ivar] * timestep
        return state


class PhysicsAromeTQ(PhysicsArome):
    """
    AROME physics with T and q as prognostic variables
    """

    def __init__(self, dt, method, name, tag, case, grid, pyecrad=None,
                 namel='default', dx=0., dy=0., attrs=None, budgets=False,
                 vertical_advection='centred'):
        """
        :param dt: timestep (s)
        :param method: 'step-by-step' or 'one-step'
        :param name: full name of the execution
        :param tag: tag to identify the execution
        :param case: Case instance describing the case
        :param grid: Grid object instance
        :param pyecrad: path to the pyecrad.py file
        :param namel: namelist to use: as a file name or a dictionnary
        :param dx, dy: mesh size
        :param attrs: dictionnary holding caes attributes to override
        :param budgets: True to add the budgets to the output
        :param vertical_advection: scheme of the vertical advection ('centred' or 'upwind')
        """
        super().__init__(dt, method, name, tag, case, grid,
                         ['T', 'qv', 'qc', 'qi', 'qr', 'qs', 'qg', 'qh', 'u', 'v', 'w', 'tke'],
                         pyecrad, namel, dx, dy, attrs, budgets, vertical_advection)


class PhysicsAromeThetaR(PhysicsArome):
    """
    AROME physics with Theta and r as prognostic variables
    """

    def __init__(self, dt, method, name, tag, case, grid, pyecrad=None,
                 namel='default', dx=0., dy=0., attrs=None, budgets=False,
                 vertical_advection='centred'):
        """
        :param dt: timestep (s)
        :param method: 'step-by-step' or 'one-step'
        :param name: full name of the execution
        :param tag: tag to identify the execution
        :param case: Case instance describing the case
        :param grid: Grid object instance
        :param pyecrad: path to the pyecrad.py file
        :param namel: namelist to use: as a file name or a dictionnary
        :param dx, dy: mesh size
        :param attrs: dictionnary holding caes attributes to override
        :param budgets: True to add the budgets to the output
        :param vertical_advection: scheme of the vertical advection ('centred' or 'upwind')
        """
        super().__init__(dt, method, name, tag, case, grid,
                         ['Theta', 'rv', 'rc', 'ri', 'rr', 'rs', 'rg', 'rh', 'u', 'v', 'w', 'tke'],
                         pyecrad, namel, dx, dy, attrs, budgets, vertical_advection)


class PhysicsForcingTQ(PHYEX):
    """
    Only the forcing with T and q as prognostic variables
    """

    def __init__(self, dt, method, name, tag, case, grid, pyecrad=None,
                 namel='default', dx=0., dy=0., attrs=None, vertical_advection='centred'):
        """
        :param dt: timestep (s)
        :param method: 'step-by-step' or 'one-step'
        :param name: full name of the execution
        :param tag: tag to identify the execution
        :param case: Case instance describing the case
        :param grid: Grid object instance
        :param pyecrad: path to the pyecrad.py file
        :param namel: namelist to use: as a file name or a dictionnary
        :param dx, dy: mesh size
        :param attrs: dictionnary holding caes attributes to override
        :param vertical_advection: scheme of the vertical advection ('centred' or 'upwind')
        """
        super().__init__(dt, method, name, tag, case, grid,
                         ['T', 'qv', 'qc', 'qi', 'qr', 'qs', 'qg', 'qh', 'u', 'v', 'w', 'tke'],
                         pyecrad, namel, dx, dy, attrs, vertical_advection=vertical_advection)


class PhysicsForcingThetaR(PHYEX):
    """
    Only the forcing with Theta and r as prognostic variables
    """

    def __init__(self, dt, method, name, tag, case, grid, pyecrad=None,
                 namel='default', dx=0., dy=0., attrs=None, vertical_advection='centred'):
        """
        :param dt: timestep (s)
        :param method: 'step-by-step' or 'one-step'
        :param name: full name of the execution
        :param tag: tag to identify the execution
        :param case: Case instance describing the case
        :param grid: Grid object instance
        :param pyecrad: path to the pyecrad.py file
        :param namel: namelist to use: as a file name or a dictionnary
        :param dx, dy: mesh size
        :param attrs: dictionnary holding caes attributes to override
        :param vertical_advection: scheme of the vertical advection ('centred' or 'upwind')
        """
        super().__init__(dt, method, name, tag, case, grid,
                         ['Theta', 'rv', 'rc', 'ri', 'rr', 'rs', 'rg', 'rh', 'u', 'v', 'w', 'tke'],
                         pyecrad, namel, dx, dy, attrs, vertical_advection=vertical_advection)
