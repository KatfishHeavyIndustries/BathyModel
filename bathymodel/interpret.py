# BathyModel — © Katfish Heavy Industries
# Licensed under the GNU GPL version 3; see LICENSE.
"""Settle what a survey's numbers mean: feet or metres, depths or elevations."""

from dataclasses import replace

import numpy as np

# State Plane uses the US survey foot. The international foot differs by 2 parts
# per million, which is several feet at State Plane coordinates.
US_SURVEY_FOOT_M = 1200 / 3937

_UNIT_NAMES = {'ft': 'feet', 'm': 'metres'}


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


def _settle_unit(survey, wanted, log):
    if survey.coord_unit is not None:
        return survey.coord_unit
    if wanted != 'auto':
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
    # Elevation grids are sometimes published as positive depths
    stated = survey.z_is
    if stated == 'elevation' and survey.z.min() >= 0:
        stated = None
        log("  ⚠  Every value is positive — treating them as depths. "
            "If they are heights, set Z Values to Elevations.")
    # In a merge the setting fills in for files that do not say, and must not
    # turn over the ones that do
    if wanted != 'auto' and not (merging and stated):
        return wanted
    if stated:
        return stated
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
