"""
Conversion of the results of an experiment into a netCDF file following the DEPHY common
format (dephycf) for SCM outputs, as done by EMS (https://github.com/romainroehrig/EMS,
examples/post.dephycf/variables.py and ems/lfa2nc_dephycf.py):
- variable names, units and standard_name attributes of the dephycf table of EMS
- levf (full levels) and levh (half levels) dimensions, time dimension in seconds since the
  start date of the case
- NETCDF3_CLASSIC format, float32 values, 1.e20 as missing value
Variables without dephycf equivalent are written with their phyex1d name, except the ones whose
information is already in the file (mixing ratios, kinematic surface fluxes...).
Budgets (bu_<scheme>_<variable>_<process> variables) are summed by scheme and converted into
the dephycf tendencies.
"""

import os

import h5py
import netCDF4
import numpy

from pppy import VAR_NAME, VAR_UNIT

from . import Phyex1DError
from . import Cst

MISSING_VALUE = numpy.float32(1.e20)

# dephycf variables used (units and standard_name from EMS examples/post.dephycf/variables.py)
DEPHYCF_VARIABLES = {
    # Dynamical and thermodynamical variables
    'pfull': ('Pa', 'air_pressure_on_model_levels'),
    'zfull': ('m', 'height_on_model_levels'),
    'zhalf': ('m', 'height_on_model_half_levels'),
    'ta': ('K', 'air_temperature'),
    'theta': ('K', 'air_potential_temperature'),
    'qv': ('1', 'specific_humidity'),
    'ql': ('1', 'mass_fraction_of_cloud_liquid_water_in_air'),
    'qi': ('1', 'mass_fraction_of_cloud_ice_water_in_air'),
    'qr': ('1', 'mass_fraction_of_rain_water_in_air'),
    'qsn': ('1', 'mass_fraction_of_snow_water_in_air'),
    'qt': ('1', 'total_water_content'),
    'tke': ('m2 s-2', 'specific_turbulent_kinetic_energy'),
    'ua': ('m s-1', 'eastward_wind'),
    'va': ('m s-1', 'northward_wind'),
    'wa': ('m s-1', 'updward_air_velocity'),
    # Cloud variables
    'cl': ('-', 'cloud_area_fraction_in_atmospheric_layer'),
    # Radiation variables
    'rld': ('W m-2', 'downwelling_longwave_flux_in_air'),
    'rlu': ('W m-2', 'upwelling_longwave_flux_in_air'),
    'rsd': ('W m-2', 'downwelling_shortwave_flux_in_air'),
    'rsu': ('W m-2', 'upwelling_shortwave_flux_in_air'),
    # Surface turbulent fluxes
    'hfls': ('W m-2', 'surface_upward_latent_heat_flux'),
    'hfss': ('W m-2', 'surface_upward_sensible_heat_flux'),
    'z0': ('m', 'z0'),
    # Near-surface variables
    'ps': ('Pa', 'surface_pressure'),
    'ts': ('K', 'surface_temperature'),
    'tskin': ('K', 'skin_surface_temperature'),
    # Turbulence variables
    'sigs': ('1', 'Subgrid Standard Deviation of s (LNEBECT)'),
    # Physical tendencies
    'tnta': ('K s-1', 'tendendy_of_air_temperature'),
    'tnta_adv': ('K s-1', 'tendendy_of_air_temperature_due_to_advection'),
    'tnta_advv': ('K s-1', 'tendendy_of_air_temperature_due_to_vertical_advection'),
    'tnta_nud': ('K s-1', 'tendendy_of_air_temperature_due_to_nudging'),
    'tnta_conv': ('K s-1', 'tendendy_of_air_temperature_due_to_convection'),
    'tnta_micro': ('K s-1', 'tendency_of_air_temperarure_due_to_microphysics'),
    'tnta_turb': ('K s-1', 'tendency_of_air_temperarure_due_to_turbulence'),
    'tnta_rad': ('K s-1', 'tendency_of_air_temperarure_due_to_radiation'),
    'tnta_radlw': ('K s-1', 'tendency_of_air_temperarure_due_to_lw_radiation'),
    'tnta_radsw': ('K s-1', 'tendency_of_air_temperarure_due_to_sw_radiation'),
    'tnta_other': ('K s-1', 'tendendy_of_air_temperature_due_to_other_processes'),
    'tnthlscp': ('K s-1', 'Potential Temperature Tendency due to Large-scale Condensation and '
                          'Precipitation'),
    'tnthpbl': ('K s-1', 'Potential Temperature Tendency due to Turbulence'),
    'tnthrlw': ('K s-1', 'Potential Temperature Tendency due to LW Radiation'),
    'tnthrsw': ('K s-1', 'Potential Temperature Tendency due to SW Radiation'),
    'tnthshc': ('K s-1', 'Potential Temperature Tendency due to Shallow Convection'),
    'tnqv': ('s-1', 'tendency_of_specific_humidity'),
    'tnqv_adv': ('s-1', 'tendency_of_specific_humidity_due_to_advection'),
    'tnqv_advv': ('s-1', 'tendency_of_specific_humidity_due_to_vertical_advection'),
    'tnqv_nud': ('s-1', 'tendency_of_specific_humidity_due_to_nudging'),
    'tnqv_micro': ('s-1', 'tendency_of_specific_humidity_due_to_microphysics'),
    'tnqv_turb': ('s-1', 'tendency_of_specific_humidity_due_to_turbulence'),
    'tnqv_other': ('s-1', 'tendency_of_specific_humidity_due_to_other_processes'),
    'tnqt_micro': ('s-1', 'tendency_of_total_water_due_to_microphysics'),
    'tnqt_turb': ('s-1', 'tendency_of_total_water_due_to_turbulence'),
    'tnqt_shconv': ('s-1', 'tendency_of_total_water_due_shallow_convection'),
    'tnql': ('s-1', 'Liquid Water Tendency due to Physics'),
    'tnqi': ('s-1', 'Ice Water Tendency due to Physics'),
    'tnqr': ('s-1', 'Rain Tendency due to Physics'),
    'tnqsn': ('s-1', 'Snow Tendency due to Physics'),
    'tnua': ('m s-2', 'tendency_of_eastward_wind'),
    'tnua_adv': ('m s-2', 'tendency_of_eastward_wind_due_to_advection'),
    'tnua_advv': ('m s-2', 'tendency_of_eastward_wind_due_to_vertical_advection'),
    'tnua_nud': ('m s-2', 'tendency_of_eastward_wind_due_to_nudging'),
    'tnua_geo': ('m s-2', 'tendency_of_eastward_wind_due_to_geostrophic_forcing'),
    'tnua_conv': ('m s-2', 'tendency_of_eastward_wind_due_to_convection'),
    'tnua_turb': ('m s-2', 'tendency_of_eastward_wind_due_to_turbulence'),
    'tnva': ('m s-2', 'tendency_of_northward_wind'),
    'tnva_adv': ('m s-2', 'tendency_of_northward_wind_due_to_advection'),
    'tnva_advv': ('m s-2', 'tendency_of_northward_wind_due_to_vertical_advection'),
    'tnva_nud': ('m s-2', 'tendency_of_northward_wind_due_to_nudging'),
    'tnva_geo': ('m s-2', 'tendency_of_northward_wind_due_to_geostrophic_forcing'),
    'tnva_conv': ('m s-2', 'tendency_of_northward_wind_due_to_convection'),
    'tnva_turb': ('m s-2', 'tendency_of_northward_wind_due_to_turbulence'),
    # TKE budget (dephycf turbulence variables, units not given in the EMS table)
    'TKEPRDY': ('m2 s-3', 'TKEPRDY'),
    'TKEPRTH': ('m2 s-3', 'TKEPRTH'),
    'TKEDIF': ('m2 s-3', 'TKEDIF'),
    'TKEDISS': ('m2 s-3', 'TKEDISS'),
}

# Variables without dephycf equivalent, written with names built on the dephycf pattern
EXTRA_VARIABLES = {
    'qg': ('1', 'mass_fraction_of_graupel_in_air'),
    'qh': ('1', 'mass_fraction_of_hail_in_air'),
    'lat': ('degrees_north', 'latitude'),
    'lon': ('degrees_east', 'longitude'),
    'Zs': ('m', 'surface_altitude'),
    'tnqg': ('s-1', 'Graupel Tendency due to Physics'),
    'tnqh': ('s-1', 'Hail Tendency due to Physics'),
    'tnta_res': ('K s-1', 'residual_of_the_air_temperature_budget'),
    'tnqv_res': ('s-1', 'residual_of_the_specific_humidity_budget'),
    'tnua_res': ('m s-2', 'residual_of_the_eastward_wind_budget'),
    'tnva_res': ('m s-2', 'residual_of_the_northward_wind_budget'),
}

# dephycf name: phyex1d variable
STATE_VARIABLES = {
    'pfull': 'P', 'zfull': 'Z_mass', 'zhalf': 'Z_flux',
    'ta': 'T', 'theta': 'Theta',
    'qv': 'qv', 'ql': 'qc', 'qi': 'qi', 'qr': 'qr', 'qsn': 'qs', 'qg': 'qg', 'qh': 'qh',
    'qt': 'qt', 'tke': 'tke', 'ua': 'u', 'va': 'v', 'wa': 'w', 'cl': 'CF',
    'rld': 'lw_dn', 'rlu': 'lw_up', 'rsd': 'sw_dn', 'rsu': 'sw_up',
    'hfls': 'slhf', 'hfss': 'sshf', 'z0': 'z0', 'ps': 'Ps', 'ts': 'Ts', 'tskin': 'Tskin',
    'sigs': 'sigs', 'lat': 'lat', 'lon': 'lon', 'Zs': 'Zs',
}

# phyex1d variables not written because their information is already in the file
REDUNDANT_VARIABLES = {
    't',  # time coordinate
    'rv', 'rc', 'rr', 'ri', 'rs', 'rg', 'rh', 'rt',  # mixing ratios (specific contents written)
    'sfth', 'sfrv', 'swf',  # surface fluxes in other units (hfss, hfls written)
    'dt_rad_lw', 'dt_rad_sw',  # temperature tendencies (tnta_radlw, tnta_radsw written)
}

# Budgets: (phyex1d scheme, processes or None for all) -> dephycf name for each budget variable
# (TH budgets are potential temperature tendencies, converted into temperature tendencies
# for the tnta_* variables; mixing ratio budgets are converted into specific content
# tendencies)
BUDGET_GROUPS = [
    # (dephycf name, phyex1d variable, schemes, processes (None for all), conversion)
    ('tnta_turb', 'TH', ('turb', ), None, 'exner'),
    ('tnthpbl', 'TH', ('turb', ), None, None),
    ('tnqv_turb', 'RV', ('turb', ), None, 'q'),
    ('tnqt_turb', 'RT', ('turb', ), None, 'qt'),
    ('tnua_turb', 'U', ('turb', ), None, None),
    ('tnva_turb', 'V', ('turb', ), None, None),
    ('TKEPRDY', 'TKE', ('turb', ), ('DP', ), None),
    ('TKEPRTH', 'TKE', ('turb', ), ('TP', ), None),
    ('TKEDIF', 'TKE', ('turb', ), ('TR', ), None),
    ('TKEDISS', 'TKE', ('turb', ), ('DISS', ), None),
    ('tnta_conv', 'TH', ('shallow', ), None, 'exner'),
    ('tnthshc', 'TH', ('shallow', ), None, None),
    ('tnqt_shconv', 'RV', ('shallow', ), None, 'qt'),  # shallow RV budget is the rt tendency
    ('tnua_conv', 'U', ('shallow', ), None, None),
    ('tnva_conv', 'V', ('shallow', ), None, None),
    ('tnta_micro', 'TH', ('adjust', 'micro'), None, 'exner'),
    ('tnthlscp', 'TH', ('adjust', 'micro'), None, None),
    ('tnqv_micro', 'RV', ('adjust', 'micro'), None, 'q'),
    ('tnqt_micro', 'RT', ('adjust', 'micro'), None, 'qt'),
    ('tnta_radlw', 'TH', ('rad', ), ('LW', ), 'exner'),
    ('tnta_radsw', 'TH', ('rad', ), ('SW', ), 'exner'),
    ('tnthrlw', 'TH', ('rad', ), ('LW', ), None),
    ('tnthrsw', 'TH', ('rad', ), ('SW', ), None),
    ('tnta_adv', 'TH', ('forc', ), ('ADV', ), 'exner'),
    ('tnqv_adv', 'RV', ('forc', ), ('ADV', ), 'q'),
    ('tnua_adv', 'U', ('forc', ), ('ADV', ), None),
    ('tnva_adv', 'V', ('forc', ), ('ADV', ), None),
    ('tnta_advv', 'TH', ('forc', ), ('SUBS', ), 'exner'),
    ('tnqv_advv', 'RV', ('forc', ), ('SUBS', ), 'q'),
    ('tnua_advv', 'U', ('forc', ), ('SUBS', ), None),
    ('tnva_advv', 'V', ('forc', ), ('SUBS', ), None),
    ('tnta_rad', 'TH', ('forc', ), ('RAD', ), 'exner'),
    ('tnta_nud', 'TH', ('forc', ), ('NUD', ), 'exner'),
    ('tnqv_nud', 'RV', ('forc', ), ('NUD', ), 'q'),
    ('tnua_nud', 'U', ('forc', ), ('NUD', ), None),
    ('tnva_nud', 'V', ('forc', ), ('NUD', ), None),
    ('tnua_geo', 'U', ('forc', ), ('GEO', ), None),
    ('tnva_geo', 'V', ('forc', ), ('GEO', ), None),
    ('tnta_other', 'TH', ('driver', ), None, 'exner'),
    ('tnqv_other', 'RV', ('driver', ), None, 'q'),
    ('tnta', 'TH', ('all', ), ('TOT', ), 'exner'),
    ('tnqv', 'RV', ('all', ), ('TOT', ), 'q'),
    ('tnua', 'U', ('all', ), ('TOT', ), None),
    ('tnva', 'V', ('all', ), ('TOT', ), None),
    ('tnta_res', 'TH', ('all', ), ('RES', ), 'exner'),
    ('tnqv_res', 'RV', ('all', ), ('RES', ), 'q'),
    ('tnua_res', 'U', ('all', ), ('RES', ), None),
    ('tnva_res', 'V', ('all', ), ('RES', ), None),
]
# Tendencies of the hydrometeors due to the physics (all schemes except forcings, driver and all)
PHYSICS_SCHEMES = ('adjust', 'micro', 'turb', 'shallow', 'rad')
HYDROMETEOR_TENDENCIES = {'tnql': 'RC', 'tnqi': 'RI', 'tnqr': 'RR', 'tnqsn': 'RS',
                          'tnqg': 'RG', 'tnqh': 'RH'}
WATER_VARIABLES = ('RV', 'RC', 'RR', 'RI', 'RS', 'RG', 'RH')


def _budget_sum(hdf5, variables, schemes, processes):
    """
    Sum of the budgets
    :param hdf5: result file
    :param variables: budget variables (TH, RV...)
    :param schemes: list of schemes
    :param processes: list of processes, None for all
    :return: sum (None if no budget variable is found)
    """
    result = None
    for key in hdf5:
        if key.startswith('bu_') and key.count('_') >= 3:
            _, scheme, var, process = key.split('_', 3)
            if var in variables and scheme in schemes and \
               (processes is None or process in processes):
                result = hdf5[key][...] if result is None else result + hdf5[key][...]
    return result


def budgets(hdf5):
    """
    dephycf tendencies computed from the budgets of a result file
    :param hdf5: result file (h5py File)
    :return: dictionary {dephycf name: values}
    """
    if not any(key.startswith('bu_') for key in hdf5):
        return {}
    cst = Cst()
    exner = (hdf5['P'][...] / 1.E5) ** (cst.Rd / cst.Cpd)
    qt = sum(hdf5[var][...] for var in ('qv', 'qc', 'qr', 'qi', 'qs', 'qg', 'qh') if var in hdf5)
    conversion = {None: 1., 'exner': exner,
                  'q': 1. - qt,  # dq = dr / (1 + rt), neglecting the change of rt
                  'qt': (1. - qt) ** 2}  # dqt = drt / (1 + rt)**2
    result = {}
    for name, var, schemes, processes, conv in BUDGET_GROUPS:
        variables = WATER_VARIABLES if var == 'RT' else (var, )
        values = _budget_sum(hdf5, variables, schemes, processes)
        if values is not None:
            result[name] = values * conversion[conv]
    for name, var in HYDROMETEOR_TENDENCIES.items():
        values = _budget_sum(hdf5, (var, ), PHYSICS_SCHEMES, None)
        if values is not None:
            result[name] = values * conversion['q']
    return result


def start_date(hdf5):
    """
    Start date of the case
    :param hdf5: result file (h5py File)
    :return: start date as a string, None if unknown
    """
    inputfile = str(hdf5.attrs.get('inputfile', ''))
    if os.path.exists(inputfile):
        try:
            with netCDF4.Dataset(inputfile) as case:
                if 'start_date' in case.ncattrs():
                    return str(case.getncattr('start_date'))
        except OSError:
            pass
    return None


def export(hdf5file, ncfile):
    """
    Converts a result file into a netCDF file following the DEPHY common format
    :param hdf5file: result file of an experiment
    :param ncfile: netCDF file to produce
    """
    with h5py.File(hdf5file, 'r') as hdf5:
        time = hdf5['t'][...]
        nlev = hdf5['P'].shape[1]

        # Variables to write: {name: (values, units, standard_name, original name)}
        variables = {}
        for name, var in STATE_VARIABLES.items():
            if var in hdf5:
                units, std_name = {**DEPHYCF_VARIABLES, **EXTRA_VARIABLES}[name]
                variables[name] = (hdf5[var][...], units, std_name, var)
        for name, values in budgets(hdf5).items():
            units, std_name = {**DEPHYCF_VARIABLES, **EXTRA_VARIABLES}[name]
            variables[name] = (values, units, std_name, 'budgets')
        # Variables without dephycf equivalent
        for var in hdf5:
            if var not in STATE_VARIABLES.values() and var not in REDUNDANT_VARIABLES and \
               not var.startswith('bu_'):
                if var in variables:
                    raise Phyex1DError(f'Name conflict for variable {var}')
                variables[var] = (hdf5[var][...], VAR_UNIT.get(var, None) or '-',
                                  VAR_NAME.get(var, '') or var, var)

        date = start_date(hdf5)
        attrs = {key: str(value) for key, value in hdf5.attrs.items()}

    with netCDF4.Dataset(ncfile, 'w', format='NETCDF3_CLASSIC') as nc:
        for key, value in attrs.items():
            nc.setncattr(key, value)
        nc.createDimension('levf', nlev)
        levf = nc.createVariable('levf', 'i4', ('levf', ))
        levf.standard_name = 'full_level_number'
        levf.units = '-'
        levf.axis = 'Z'
        levf[:] = range(0, nlev)
        nc.createDimension('levh', nlev + 1)
        levh = nc.createVariable('levh', 'i4', ('levh', ))
        levh.standard_name = 'half_level_number'
        levh.units = '-'
        levh.axis = 'Z'
        levh[:] = range(0, nlev + 1)
        nc.createDimension('time', None)
        times = nc.createVariable('time', 'f4', ('time', ))
        times.calendar = 'gregorian'
        times.axis = 'T'
        times.units = 'seconds' if date is None else f'seconds since {date}'
        times[:] = time

        for name, (values, units, std_name, original) in variables.items():
            values = numpy.asarray(values, dtype=numpy.float64)
            values = values.reshape((values.shape[0], -1))  # (time, ) or (time, 1) -> (time, 1)
            if values.shape[1] == nlev:
                dims, coordinates = ('time', 'levf'), 'time zfull'
            elif values.shape[1] == nlev + 1:
                dims, coordinates = ('time', 'levh'), 'time zhalf'
            elif values.shape[1] == 1:
                dims, coordinates = ('time', ), 'time'
                values = values[:, 0]
            else:
                raise Phyex1DError(f'Unexpected shape for variable {original}: {values.shape}')
            ncvar = nc.createVariable(name, 'f4', dims, fill_value=MISSING_VALUE)
            ncvar.missing_value = MISSING_VALUE
            ncvar.standard_name = std_name
            ncvar.units = units
            ncvar.coordinates = coordinates
            ncvar.original_name = original
            ncvar[...] = numpy.ma.masked_invalid(values).astype(numpy.float32)
