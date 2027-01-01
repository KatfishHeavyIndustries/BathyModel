# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3 or later, with an additional permission
# under section 7 for Microsoft's runtime libraries; see NOTICE.txt and LICENSE.
"""Settle what a survey's numbers mean: feet, metres or degrees, depths or elevations."""

import re
from dataclasses import replace

import numpy as np

from .config import InputError
from .surface import estimate_spacing

# State Plane uses the US survey foot. The international foot differs by 2 parts
# per million, which is several feet at State Plane coordinates.
US_SURVEY_FOOT_M = 1200 / 3937

_UNIT_NAMES = {'ft': 'feet', 'm': 'metres'}
_ORDERS     = {'latlon': 'Latitude, Longitude', 'lonlat': 'Longitude, Latitude'}


def guess_unit(x, y):
    """
    Guess the unit of projected US coordinates. Returns (unit, confident).

    Feet are certain only where no US system in metres reaches. UTM is
    recognisable from its easting and northing, except where State Plane feet
    in Massachusetts land on the same numbers as UTM along the Gulf coast.
    """
    x_med = float(np.median(np.abs(x)))
    y_med = float(np.median(np.abs(y)))
    if x_med > 4_500_000 or y_med > 10_000_000:
        return 'ft', True
    if 80_000 <= x_med <= 1_100_000 and y_med > 1_500_000:
        ambiguous = 2_600_000 <= y_med <= 3_300_000
        return 'm', 160_000 <= x_med <= 834_000 and not ambiguous
    return 'ft', False


def guess_z_direction(z):
    """
    Guess whether z holds depths or elevations. Returns (z_is, confident).

    One sign throughout settles it. With both signs, a survey is taken as
    elevations if most points or the largest values are negative.
    """
    negative = float(np.mean(z < 0))
    if negative == 0:
        return 'depth', True
    if negative == 1:
        return 'elevation', True
    elevation = np.median(z) < 0 or -z.min() > z.max()
    return ('elevation' if elevation else 'depth'), not 0.05 < negative < 0.95


def _looks_like_degrees(a, b):
    """
    Whether two columns of small numbers are degrees and not a local grid in feet
    or metres. A survey in degrees has points close together and needs at least
    four decimal places: the third is still 100 m on the ground.
    """
    decimals = max(np.mean(np.abs(v - np.round(v, 3)) > 1e-7) for v in (a, b))
    return decimals > 0.5 and estimate_spacing(np.column_stack([a, b])) <= 0.05


def find_lonlat(a, b, wanted='auto', named=None, merging=False, log=print):
    """
    Decide whether the first two columns of a text file are latitude and longitude.
    Returns (longitude, latitude), or None if they are projected or local coordinates.

    wanted : the Units setting. An order set there is used exactly as written.
    named  : 'latlon' or 'lonlat' if the file's header names the columns.
    """
    def fits(order):
        lat, lon = (a, b) if order == 'latlon' else (b, a)
        return np.abs(lat).max() <= 90 and np.abs(lon).max() <= 360

    order, as_written = None, False
    if wanted in _ORDERS:
        if fits(wanted):
            order, as_written = wanted, True
        elif not merging:   # in a merge the setting may be meant for another file
            raise InputError(f"Units is set to {_ORDERS[wanted]}, but the values in this file "
                             f"do not fit that. Try the other order, or Auto.")
    if order is None and named and fits(named):
        order = named
    if order is None:
        possible = [o for o in _ORDERS if fits(o)]
        if wanted in _UNIT_NAMES or not possible or not _looks_like_degrees(a, b):
            return None
        if len(possible) == 2:
            # A column entirely below -60 is a western longitude, not Antarctica
            west = [o for o, lon in (('latlon', b), ('lonlat', a)) if lon.max() < -60]
            us   = [o for o, lat, lon in (('latlon', a, b), ('lonlat', b, a)) if _in_us(lat, -lon)]
            possible = west if len(west) == 1 else us or possible
        order = possible[0]
        if len(possible) == 2:
            order = 'lonlat'   # X, Y, as in other .xyz files
            log("  ⚠  These look like degrees, but either column could be the latitude — taken as "
                f"{_ORDERS[order]}. If that is wrong, set Units to {_ORDERS['latlon']}.")

    lat, lon = (a, b) if order == 'latlon' else (b, a)
    log(f"  Detected {_ORDERS[order]} in degrees" + (" (as set)" if as_written else ""))
    if not as_written and _in_us(lat, -lon):
        log("  ⚠  Longitudes are positive but fit the United States, so they are taken as west. "
            f"If the survey is in Asia, set Units to {_ORDERS[order]}.")
        lon = -lon
    if lon.min() >= 180:
        lon = lon - 360   # 0 to 360 east
    elif lon.max() - lon.min() > 180:
        lon = lon % 360   # a survey across the 180° line
    return lon, lat


def _in_us(lat, lon):
    """Whether every point is in the range of the continental United States."""
    return lat.min() >= 24 and lat.max() <= 50 and lon.min() >= -125 and lon.max() <= -65


def _describe_coordinates(survey):
    name = re.match(r'\w+\["([^"]+)"', survey.crs or '')
    name = name.group(1) if name else survey.crs
    kind = 'latitude and longitude' if survey.lonlat else f'projected, {_UNIT_NAMES[survey.coord_unit]}'
    return f"  Coordinates: {kind}" + (f" ({name})" if name else "")


def _settle_unit(survey, wanted, log):
    if survey.coord_unit is not None:
        log(_describe_coordinates(survey))
        return survey.coord_unit
    if wanted in _UNIT_NAMES:
        log(f"  Coordinates: {_UNIT_NAMES[wanted]} (as set)")
        return wanted
    unit, confident = guess_unit(survey.x, survey.y)
    log("  Detected metric coordinates (UTM/projected metres)" if unit == 'm' else
        "  Detected survey-feet coordinates")
    if not confident:
        log(f"  ⚠  The file does not state its units and {_UNIT_NAMES[unit]} is a guess. "
            f"If the scale looks wrong, set Units.")
    return unit


def _settle_z(survey, wanted, merging, log):
    # In a merge the setting fills in for files that do not say, and must not
    # turn over the ones that do
    if wanted != 'auto' and not (merging and survey.z_is):
        return wanted
    if survey.z_is:
        return survey.z_is
    z_is, confident = guess_z_direction(survey.z)
    if not confident:
        other = {'depth': 'Elevations', 'elevation': 'Depths'}[z_is]
        log(f"  ⚠  Z has both positive and negative values — treating them as {z_is}s. "
            f"If the model is upside down, set Z Values to {other}.")
    return z_is


def interpret(survey, units='auto', z_values='auto', merging=False, log=print):
    """Return the survey with its unit known and z as positive-up elevation."""
    unit = _settle_unit(survey, units, log)
    z_is = _settle_z(survey, z_values, merging, log)
    return replace(survey, coord_unit=unit, z_is='elevation',
                   z=-survey.z if z_is == 'depth' else survey.z)


def convert_unit(survey, unit):
    """Convert coordinates and elevations between feet and metres."""
    if survey.coord_unit == unit:
        return survey
    k = US_SURVEY_FOOT_M if unit == 'm' else 1 / US_SURVEY_FOOT_M
    return replace(survey, x=survey.x * k, y=survey.y * k, z=survey.z * k, coord_unit=unit)
