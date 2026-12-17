"""
Minimal base class for physics schemes
"""

import logging

import numpy
from pppy import PPPY
from scipy.interpolate import RegularGridInterpolator

from . import Cst
from . import Phyex1DError


# Surface temperatures, and the forcing variables to use (in order of preference)
SURFACE_TEMPERATURES = {'Ts': ('ts_forc', 'tskin'), 'Tskin': ('tskin', 'ts_forc')}


class PhysicsBase(PPPY):
    """
    Base class for 1D model physics schemes

    This class is not intended to be used directly.

    The first line of the docstring of the classes is used to describe them in the help
    message of phyex1d-exp_run.
    """

    # Description of the options of the constructor (arguments with a default value, except
    # those set by ExperimentRunner), used in the help message of phyex1d-exp_run
    OPTIONS_HELP = {
        'vertical_advection': "scheme used for the vertical advection by the large-scale "
                              "vertical velocity (subsidence): 'centred' (second order, vertical "
                              "velocity on mass levels) or 'upwind' (first order, vertical "
                              "velocity on flux levels, as in Meso-NH)",
    }
    VERTICAL_ADVECTION_SCHEMES = ('centred', 'upwind')

    # Budget variables, in the order of the NBUDGET_* indexes of MODD_BUDGET (PHYEX),
    # and corresponding state variables
    BUDGET_VARIABLES = ('U', 'V', 'W', 'TH', 'TKE', 'RV', 'RC', 'RR', 'RI', 'RS', 'RG', 'RH')
    BUDGET_STATE_NAMES = {'U': 'u', 'V': 'v', 'W': 'w', 'TH': 'Theta', 'TKE': 'tke',
                          'RV': 'rv', 'RC': 'rc', 'RR': 'rr', 'RI': 'ri', 'RS': 'rs',
                          'RG': 'rg', 'RH': 'rh'}

    def __init__(self, dt, method, name, tag, case, grid, prognostic_variables,
                 vertical_advection='centred'):
        # The keyword arguments are stored as attributes of the result files
        super().__init__(dt, method, name, tag, inputfile=case.description,
                         grid=grid.filename, experiment_name=name,
                         physics_class=type(self).__name__)
        if vertical_advection not in self.VERTICAL_ADVECTION_SCHEMES:
            raise Phyex1DError(f'Wrong vertical_advection option: {vertical_advection} '
                               f'(must be among {self.VERTICAL_ADVECTION_SCHEMES})')
        self.vertical_advection = vertical_advection
        self.case = case
        self.grid = grid
        self.prognostic_variables = prognostic_variables
        self.cst = Cst()
        # minimum TKE (overridden by the PHYEX namelist value, None for no minimum value)
        self.tkemin = 1e-6
        # Scalar variables of the state (e.g. LIMA concentrations), transported by the
        # vertical advection of the forcing
        self.scalar_variables = []
        # Budgets: bu_<scheme>_<variable>_<process> variables of the state, tendencies of
        # the potential temperature (TH), mixing ratios (RV...), wind (U, V, W) and TKE
        self.budgets = False  # budgets activation
        self._budget_keys = None  # list of the budget variables (known after a first step)
        self._budget_active = list(self.BUDGET_VARIABLES)  # budget variables computed

    # Budgets

    def budget_add(self, state, key, value):
        """
        Add a contribution to a budget variable of the state
        :param state: state dictionary
        :param key: name of the budget variable (bu_<scheme>_<variable>_<process>)
        :param value: contribution (tendency)
        """
        if self._budget_keys is not None and key not in self._budget_keys:
            logging.warning('Budget %s was not found during the first step, it is ignored', key)
        else:
            state[key] = state.get(key, 0.) + value

    def budget_fields(self, state):
        """
        Values of the budget variables
        :param state: state dictionary
        :return: None if budgets are not activated, a dictionary {budget variable: field} otherwise
        """
        if not self.budgets:
            return None
        tmp = dict(state)
        self.add_conversions(tmp)
        return {var: numpy.array(tmp[self.BUDGET_STATE_NAMES[var]], copy=True)
                for var in self._budget_active}

    def budget_record(self, state, before, scheme, process, variables, timestep):
        """
        Record the contribution of an operation done on the state
        :param state: state dictionary, after the operation
        :param before: output of budget_fields called before the operation
        :param scheme: name of the scheme (forc for forcings, driver for operations done by the
                       driver...)
        :param process: name of the process
        :param variables: list of the state variables modified by the operation
        :param timestep: timestep (s)
        """
        if before is None:
            return
        after = self.budget_fields(state)
        budget_vars = set()
        for var in variables:
            if var in ('T', 'Theta'):
                budget_vars.add('TH')
            elif var.startswith('q') and var != 'qt':
                # A specific content modifies all the mixing ratios
                budget_vars.update(['RV', 'RC', 'RR', 'RI', 'RS', 'RG', 'RH'])
            else:
                budget_vars.update([bvar for bvar, name in self.BUDGET_STATE_NAMES.items()
                                    if name == var])
        for var in self._budget_active:
            if var in budget_vars:
                self.budget_add(state, f'bu_{scheme}_{var}_{process}',
                                (after[var] - before[var]) / timestep)

    def setup(self, init_state, duration):
        """Set up the scheme. Override in subclasses."""

    def finalize(self):
        """Tear down the scheme. Override in subclasses."""

    def execute(self, previous_state, timestep, timestep_number):
        """
        Advance the state by one timestep

        Parameters
        ----------
        previous_state : dict
            Dictionary holding all the variables.
        timestep : float
            Timestep (s)
        timestep_number : int
            Current time step number

        Returns
        -------
        dict
            State after time integration
        """
        if self.budgets:
            # Budgets of the previous step are reset
            for key in [key for key in previous_state if key.startswith('bu_')]:
                del previous_state[key]
            begin = self.budget_fields(previous_state)
        new_state = self.step(previous_state, timestep, timestep_number)
        new_state = self.forcing(new_state, timestep, timestep_number)
        self.add_vertical_coordinate(new_state)
        self.add_conversions(new_state)
        if self.budgets:
            # Total tendency over the step, and part not explained by the budgets
            end = self.budget_fields(new_state)
            for var in self._budget_active:
                total = (end[var] - begin[var]) / timestep
                explained = sum(value for key, value in new_state.items()
                                if key.startswith('bu_') and key.split('_')[2] == var)
                self.budget_add(new_state, f'bu_all_{var}_TOT', total)
                self.budget_add(new_state, f'bu_all_{var}_RES', total - explained)
            if self._budget_keys is not None:
                # Budgets not computed during this step
                for key in self._budget_keys:
                    if key not in new_state:
                        new_state[key] = numpy.zeros(new_state['P'].shape)
        return new_state

    def step(self, state, timestep, timestep_number):
        """
        Physics step. Override in subclasses.

        Returns the state unchanged by default.
        """
        return state

    def add_vertical_coordinate(self, state):
        """
        Add vertical coordinate to the state

        Parameters
        ----------
        state : dict
            Current state
        """
        state['Z_mass'] = self.grid.get_altitude('MASS', state, self.prognostic_variables)
        state['P'] = self.grid.get_pressure('MASS', state, self.prognostic_variables)
        state['Z_flux'] = self.grid.get_altitude('FLUX', state, self.prognostic_variables)
        top = -1 if self.grid.ascending else 0
        if numpy.all(state['Z_flux'][top] == numpy.inf):
            state['Z_flux'][top] = state['Z_flux'][-2 if self.grid.ascending else 1]

    def add_conversions(self, state):
        """
        Add derived variables to the state

        Parameters
        ----------
        state : dict
            Current state
        """
        pressure_mass = self.grid.get_pressure('MASS', state, self.prognostic_variables)
        exner = (pressure_mass / 1.E5) ** (self.cst.Rd / self.cst.Cpd)
        if 'T' in self.prognostic_variables:
            state['Theta'] = state['T'] / exner
        elif 'Theta' in self.prognostic_variables:
            state['T'] = state['Theta'] * exner

        if 'qv' in self.prognostic_variables:
            qt = state['qv'].copy()
            for var in ('qc', 'qi', 'qr', 'qs', 'qg', 'qh'):
                if var in state:
                    qt += state[var]
            state['qt'] = qt
            for v in ('v', 'c', 'i', 'r', 's', 'g', 'h'):
                if 'q' + v in state:
                    state['r' + v] = state['q' + v] / (1. - qt)
        elif 'rv' in self.prognostic_variables:
            rt = state['rv'].copy()
            for var in ('rc', 'ri', 'rr', 'rs', 'rg', 'rh'):
                if var in state:
                    rt += state[var]
            state['rt'] = rt
            for v in ('v', 'c', 'i', 'r', 's', 'g', 'h'):
                if 'r' + v in state:
                    state['q' + v] = state['r' + v] / (1. + rt)

    def build_init_state(self, init_state):
        """
        Build the initial state

        Parameters
        ----------
        init_state : dict
            Initial state dictionary to populate

        Returns
        -------
        dict
            Populated initial state
        """
        init_state = super().build_init_state(init_state)

        with self.case:
            # Surface fields
            for var in ('Zs', 'Ps', 'sshf', 'slhf', 'z0', 'z0h', 'z0q', 'Tskin', 'Ts', 'ustar',
                        'SolarIrradiance', 'albedo', 'emissivity', 'sza', 'lat', 'lon'):
                if self.case.contains(var):
                    init_state[var] = self.case.get(var, 0)
                elif var not in SURFACE_TEMPERATURES:
                    logging.warning('%s not found in the case description!', var)
            # Surface temperatures not found: forcing values (the variable corresponding the
            # best is used first)
            for var, names in SURFACE_TEMPERATURES.items():
                if var not in init_state:
                    name = next((name for name in names if self.case.contains(name)), None)
                    if name is None:
                        logging.warning('%s not found in the case description!', var)
                    else:
                        init_state[var] = self.case.get(name, 0)

            # We perform the interpolation on the natural vertical coordinate
            if self.grid.kind in ('H', 'hybridH'):
                input_coord = self.case.get('zh', 0) + self.case.get('orog', 0)
                output_coord = self.grid.get_altitude('MASS', init_state, self.prognostic_variables)
            elif self.grid.kind in ('P', 'hybridP'):
                input_coord = self.case.get('pa', 0)
                output_coord = self.grid.get_pressure('MASS', init_state, self.prognostic_variables)
            else:
                raise Phyex1DError('Wrong grid kind')

            # Interpolation of initial profiles
            for var in self.prognostic_variables:
                if var in ('qc', 'qi', 'qr', 'qs', 'qg', 'qh',
                           'rc', 'ri', 'rr', 'rs', 'rg', 'rh',
                           'w') and not self.case.contains(var):
                    init_state[var] = numpy.zeros(output_coord.shape)
                    logging.warning('%s not found in the case description!', var)
                else:
                    interp = RegularGridInterpolator((input_coord, ), self.case.get(var, 0),
                                                     bounds_error=False, fill_value=None)
                    init_state[var] = interp(output_coord)
            if self.tkemin is not None:
                init_state['tke'] = numpy.maximum(self.tkemin, init_state['tke'])

        # Vertical coordinates
        self.add_vertical_coordinate(init_state)

        # Conversions
        self.add_conversions(init_state)

        # Arrays needed to keep memory from one timestep to the other
        for var in ('ni', 'sigs', 'WEIGHT_MF_CLOUD', 'CF_MF', 'rc_MF', 'ri_MF',
                    'HLC_HRC_MF', 'HLC_HCF_MF', 'HLI_HRI_MF', 'HLI_HCF_MF'):
            init_state[var] = numpy.zeros(init_state['P'].shape)

        # Initial value
        for var in ('CF', 'dt_rad_lw', 'dt_rad_sw'):
            init_state[var] = numpy.zeros(init_state['P'].shape)
        for var in ('lw_up', 'lw_dn', 'sw_up', 'sw_dn'):
            init_state[var] = numpy.zeros((init_state['P'].shape[0] + 1, ))
        for var in ('sfrv', 'swf', 'sfth', 'sshf', 'slhf'):
            if var not in init_state:
                init_state[var] = numpy.zeros((1, ))

        return init_state

    def forcing(self, state, timestep, timestep_number):
        """
        Apply large-scale forcings to the state

        Parameters
        ----------
        state : dict
            Dictionary holding all the variables.
        timestep : float
            Timestep (s)
        timestep_number : int
            Current time step number

        Returns
        -------
        dict
            Updated state after forcing
        """
        time = timestep * timestep_number
        # All forcing variable are taken on mass levels
        if self.grid.kind in ('H', 'hybridH'):
            output_coord = self.grid.get_altitude('MASS', state, self.prognostic_variables)
        elif self.grid.kind in ('P', 'hybridP'):
            output_coord = self.grid.get_pressure('MASS', state, self.prognostic_variables)
        else:
            raise Phyex1DError('Wrong grid kind')

        with self.case:

            def profile(name, coord=None):
                """Forcing profile at the current time (on mass levels by default)"""
                coord = output_coord if coord is None else coord
                interp = self.case.get_interpolator(name, self.grid)
                return interp(numpy.column_stack(([time] * len(coord), coord)))

            def nudging(var, suffix):
                """
                Nudging of a state variable towards the <suffix>_nud profile, following the
                DEPHY common format. The nudging_<suffix> attribute is:
                  - 0: no nudging
                  - a positive value: the nudging timescale (s); nudging is then applied above
                    the zh_nudging_<suffix> height (m, above the surface) for a height-based
                    grid, or above the pa_nudging_<suffix> pressure level (Pa) for a
                    pressure-based grid, if defined
                  - -1: the inverse of the nudging timescale (s-1) is given by the
                    nudging_constant_<suffix> profile (nudging_coefficient_<suffix> in the
                    files produced by EMS)
                """
                timescale = getattr(self.case, 'nudging_' + suffix, 0)
                if timescale == 0:
                    return
                active = numpy.ones(state[var].shape, dtype=bool)
                if timescale > 0:
                    coefficient = 1. / timescale
                    if self.grid.kind in ('H', 'hybridH'):
                        zh_nudging = getattr(self.case, 'zh_nudging_' + suffix, None)
                        if zh_nudging is not None:
                            height = self.grid.get_altitude('MASS', state,
                                                            self.prognostic_variables) - \
                                     state.get('Zs', 0.)
                            active &= height >= zh_nudging
                    else:
                        pa_nudging = getattr(self.case, 'pa_nudging_' + suffix, None)
                        if pa_nudging is not None:
                            active &= self.grid.get_pressure('MASS', state,
                                                             self.prognostic_variables) <= \
                                      pa_nudging
                elif timescale == -1:
                    name = 'nudging_constant_' + suffix
                    if not self.case.contains(name) and \
                       self.case.contains('nudging_coefficient_' + suffix):
                        name = 'nudging_coefficient_' + suffix
                    coefficient = profile(name)
                else:
                    raise Phyex1DError(f'Wrong value for nudging_{suffix}: {timescale}')
                before = self.budget_fields(state)
                state[var] += numpy.where(active,
                                          coefficient * (profile(suffix + '_nud') - state[var]),
                                          0.) * timestep
                self.budget_record(state, before, 'forc', 'NUD', [var], timestep)

            # Temperature advection and nudging, radiative tendency
            if 'Theta' in self.prognostic_variables or 'T' in self.prognostic_variables:
                var = 'Theta' if 'Theta' in self.prognostic_variables else 'T'
                suffix = 'theta' if var == 'Theta' else 'ta'
                if getattr(self.case, 'adv_' + suffix) == 1:
                    before = self.budget_fields(state)
                    state[var] += profile(f'tn{suffix}_adv') * timestep
                    self.budget_record(state, before, 'forc', 'ADV', [var], timestep)
                nudging(var, suffix)
                if self.case.radiation == 'tend':
                    before = self.budget_fields(state)
                    state[var] += profile(f'tn{suffix}_rad') * timestep
                    self.budget_record(state, before, 'forc', 'RAD', [var], timestep)

            # Hydrometeors advection and nudging
            if 'rv' in self.prognostic_variables or 'qv' in self.prognostic_variables:
                var = 'rv' if 'rv' in self.prognostic_variables else 'qv'
                if getattr(self.case, 'adv_' + var) == 1:
                    before = self.budget_fields(state)
                    state[var] += profile(f'tn{var}_adv') * timestep
                    self.budget_record(state, before, 'forc', 'ADV', [var], timestep)
                nudging(var, var)

            # Wind advection and nudging
            for var, suffix in (('u', 'ua'), ('v', 'va')):
                if getattr(self.case, 'adv_' + suffix) == 1:
                    before = self.budget_fields(state)
                    state[var] += profile(f'tn{suffix}_adv') * timestep
                    self.budget_record(state, before, 'forc', 'ADV', [var], timestep)
                nudging(var, suffix)

            # Vertical advection (subsidence)
            if self.case.forc_wa == 1:
                z_mass = self.grid.get_altitude('MASS', state, self.prognostic_variables)
                variables = [var for var in self.prognostic_variables if var != 'w'] + \
                            self.scalar_variables
                before = self.budget_fields(state)
                # The tendencies are always computed on the column ordered from ground to
                # space, so that the results do not depend on the level ordering (with
                # numpy.gradient, the contributions of the levels are summed in the array order)
                order = 1 if self.grid.ascending else -1
                z_mass = z_mass[::order]
                if self.vertical_advection == 'centred':
                    w = profile('wa')[::order]
                    for var in variables:
                        grad = numpy.gradient(state[var][::order], z_mass)
                        state[var] += (- grad * w * timestep)[::order]
                else:
                    # First order upstream scheme, with the vertical velocity on the flux
                    # levels (index k: flux level under the mass level k), as in Meso-NH
                    # (FORCING and UPSTREAM_Z); above the last mass level, the gradient of the
                    # last layer is used
                    if self.grid.kind in ('H', 'hybridH'):
                        flux_coord = self.grid.get_altitude('FLUX', state,
                                                            self.prognostic_variables)
                    else:
                        flux_coord = self.grid.get_pressure('FLUX', state,
                                                            self.prognostic_variables)
                    w_flux = profile('wa', flux_coord)[::order]
                    w_down = numpy.maximum(w_flux[:-1], 0.)  # under the mass levels
                    w_down[0] = 0.  # no transport through the ground
                    w_up = numpy.minimum(w_flux[1:], 0.)  # above the mass levels
                    for var in variables:
                        field = state[var][::order]
                        grad = numpy.empty(len(field) + 1)  # on flux levels
                        grad[1:-1] = (field[1:] - field[:-1]) / (z_mass[1:] - z_mass[:-1])
                        grad[0] = 0.
                        grad[-1] = grad[-2]
                        state[var] += (- (w_down * grad[:-1] + w_up * grad[1:]) *
                                       timestep)[::order]
                self.budget_record(state, before, 'forc', 'SUBS', variables, timestep)
                # Negative values (done by the driver)
                variables = [var for var in variables
                             if var in ('qv', 'qc', 'qr', 'qi', 'qs', 'qg', 'qh',
                                        'rv', 'rc', 'rr', 'ri', 'rs', 'rg', 'rh', 'tke') or
                             var in self.scalar_variables]
                before = self.budget_fields(state)
                for var in variables:
                    state[var] = numpy.maximum(state[var], 0.)
                self.budget_record(state, before, 'driver', 'NEGA', variables, timestep)

            # Geostrophic wind (Coriolis force)
            if self.case.forc_geo == 1:
                before = self.budget_fields(state)
                f = 2. * self.cst.omega * numpy.sin(numpy.radians(state['lat']))
                state['u'] += +f * (state['v'] - profile('vg')) * timestep
                state['v'] += -f * (state['u'] - profile('ug')) * timestep
                self.budget_record(state, before, 'forc', 'GEO', ['u', 'v'], timestep)

            # Surface
            for surf_var, names in list(SURFACE_TEMPERATURES.items()) + [('Ps', ('ps_forc', ))]:
                if surf_var in state:
                    # The variable corresponding the best is used first
                    name = next((name for name in names if self.case.contains(name)), names[0])
                    interp = self.case.get_interpolator(name, self.grid)
                    state[surf_var] = interp([time])[0]
            if self.case.surface_forcing_temp == 'surface_flux':
                interp = self.case.get_interpolator('hfss', self.grid)
                state['sshf'] = interp([time])[0]
            if self.case.surface_forcing_moisture == 'surface_flux':
                interp = self.case.get_interpolator('hfls', self.grid)
                state['slhf'] = interp([time])[0]
            for var in ('z0', 'z0h', 'z0q'):
                if var in state:
                    interp = self.case.get_interpolator(var, self.grid)
                    state[var] = interp([time])[0]

            # Other fields
            interp = self.case.get_interpolator('lat', self.grid)
            state['lat'] = interp([time])[0]
            interp = self.case.get_interpolator('lon', self.grid)
            state['lon'] = interp([time])[0]

        return state
