"""
Concentrations of the radiatively active gases (other than water vapour) given to the
radiation scheme, as in Meso-NH:
  - well-mixed gases: constant volume mixing ratios (Meso-NH values, ini_modeln.f90 and
    ini_radiations_ecrad.f90 for CO2, CH4 and N2O, ecRad Meso-NH interface for O2);
  - ozone: Fortuin-Langematz climatology (zonal monthly means), interpolated as in the
    SUECOZC (time) and RADOZC (latitude and pressure) routines of the ECMWF radiation code
    used by Meso-NH.
"""

import os
import functools
import datetime
import numpy

# Volume mixing ratios of the well-mixed gases
WELL_MIXED_GASES = {'co2': 360.E-6, 'ch4': 1.72E-6, 'n2o': 310.E-9, 'o2': 0.20944}

# File holding the ozone climatology (ppmv), 12 months x 34 pressure levels x 19 latitudes
OZONE_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data',
                          'ozone_fortuin_langematz.txt')
# Pressure levels (Pa) of the climatology, completed by 0 Pa (null ozone) and 110000 Pa
# (value of the last level)
OZONE_PRESSURE = numpy.array([0., 0.3, 0.5, 0.7, 1., 1.5, 2., 3., 5., 7., 10., 15., 20., 30.,
                              50., 70., 100., 150., 200., 300., 500., 700., 1000., 1500.,
                              2000., 3000., 5000., 7000., 10000., 15000., 20000., 30000.,
                              50000., 70000., 100000., 110000.])
# Sines of the latitudes (-90, -80, ..., 90 degrees) of the climatology
OZONE_SIN_LAT = numpy.sin(numpy.radians(-90. + 10. * numpy.arange(19)))
# Conversion of a volume mixing ratio in ppmv into a mass mixing ratio (kg/kg)
OZONE_PPMV_TO_MMR = 1.E-6 * 47.9982 / 28.970
# Day of the year at the end of each month and time (minutes since the beginning of the
# year) of the middle of each month, as in SUECOZC
_MONTH_END_DAY = (31., 59.25, 90.25, 120.25, 151.25, 181.25, 212.25, 243.25, 273.25, 304.25,
                  334.25, 365.25)
_MONTH_MIDDLE = (22320., 64980., 107640., 151560., 195480., 239400., 283320., 327960.,
                 371880., 415800., 459720., 503640.)


@functools.lru_cache(maxsize=None)
def _ozone_climatology():
    """Ozone climatology (ppmv), dimensions (month, pressure level, latitude)"""
    return numpy.loadtxt(OZONE_FILE).reshape(12, 34, 19)


def _ozone_time_interpolation(date):
    """
    Climatology interpolated in time (as in SUECOZC)
    :param date: datetime.datetime object
    :return: ozone mass mixing ratio (kg/kg), dimensions (36 pressure levels of
             OZONE_PRESSURE, 19 latitudes)
    """
    day = date.day - 1
    minute = date.hour * 60. + date.minute + date.second / 60.
    if date.month == 1:
        time = day * 1440. + minute
    elif date.month == 2:
        if day == 28:
            day -= 1
        # A day in february is 28.25*24*60/28=1452.8571 min long
        time = 44640. + day * 1452.8571 + minute
    else:
        time = (_MONTH_END_DAY[date.month - 2] + day) * 1440. + minute
    time = time % 525960.  # minutes in a year of 365.25 days
    if time <= _MONTH_MIDDLE[0]:
        month1, month2 = 11, 0
        weight = (_MONTH_MIDDLE[0] - time) / 44640.
    elif time > _MONTH_MIDDLE[11]:
        month1, month2 = 11, 0
        weight = (548280. - time) / 44640.  # 548280=(365.25d + 15.5d)*24*60
    else:
        month1 = next(month for month in range(11)
                      if _MONTH_MIDDLE[month] < time <= _MONTH_MIDDLE[month + 1])
        month2 = month1 + 1
        weight = (time - _MONTH_MIDDLE[month2]) / (_MONTH_MIDDLE[month1] - _MONTH_MIDDLE[month2])
    clim = _ozone_climatology()
    result = numpy.empty((36, 19))
    result[1:35] = OZONE_PPMV_TO_MMR * (clim[month2] + weight * (clim[month1] - clim[month2]))
    result[0] = 0.
    result[35] = result[34]
    return result


def ozone(pressure_flux, lat, date):
    """
    Ozone mass mixing ratio (kg/kg) of the layers, interpolated from the Fortuin-Langematz
    climatology as in RADOZC (Meso-NH version: the value of a layer is the mean of the values
    at its two flux levels)
    :param pressure_flux: pressure (Pa) of the flux levels (in any order)
    :param lat: latitude (degrees)
    :param date: datetime.datetime object (or ISO format string)
    :return: ozone mass mixing ratio of the layers between consecutive flux levels
    """
    if isinstance(date, str):
        date = datetime.datetime.fromisoformat(date)
    clim = _ozone_time_interpolation(date)
    # Latitude interpolation: as in RADOZC, there is no interpolation in the first and last
    # intervals (latitudes -90 to -80 and 80 to 90), where the values at -90 and 80 degrees
    # are used
    sin_lat = numpy.sin(numpy.radians(float(lat)))
    ilat = next(i for i in range(18)
                if OZONE_SIN_LAT[i] <= sin_lat <= OZONE_SIN_LAT[i + 1])
    if ilat in (0, 17):
        profile = clim[:, ilat]
    else:
        weight = (sin_lat - OZONE_SIN_LAT[ilat]) / (OZONE_SIN_LAT[ilat + 1] - OZONE_SIN_LAT[ilat])
        profile = clim[:, ilat] + weight * (clim[:, ilat + 1] - clim[:, ilat])
    # Linear interpolation in pressure on the flux levels (value of the last climatology
    # level below), then mean value of the layers
    pressure_flux = numpy.asarray(pressure_flux, dtype=float)
    ozone_flux = numpy.interp(pressure_flux, OZONE_PRESSURE, profile)
    return 0.5 * (ozone_flux[1:] + ozone_flux[:-1])
