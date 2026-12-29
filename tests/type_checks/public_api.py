"""
Type assertions for the public API, checked by ``ty`` (``make type-check``).

This file is never executed: it is read by the type checker only. Each function
is called with a float, a list and an array, and its result must be an array.
"""

import numpy as np
from typing_extensions import assert_type

import thermofeel as tf
from thermofeel import approximations, excess_heat


def accepts_float(scalar: float) -> None:
    assert_type(tf.approximate_dsrp(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_apparent_temperature(scalar, scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_apparent_temperature_radiation(scalar, scalar, scalar, scalar),
        np.ndarray,
    )
    assert_type(tf.calculate_bgt(scalar, scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_dew_point_from_relative_humidity(scalar, scalar), np.ndarray
    )
    assert_type(tf.calculate_discomfort_index(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_excess_cold_factor(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_excess_heat_factor(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_heat_force(scalar), np.ndarray)
    assert_type(tf.calculate_heat_index_adjusted(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_heat_index_simplified(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_humidex(scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_mean_radiant_temperature(
            scalar, scalar, scalar, scalar, scalar, scalar, scalar
        ),
        np.ndarray,
    )
    assert_type(tf.calculate_mrt_from_bgt(scalar, scalar, scalar), np.ndarray)
    assert_type(tf.calculate_nonsaturation_vapour_pressure(scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_normal_effective_temperature(scalar, scalar, scalar), np.ndarray
    )
    assert_type(tf.calculate_pmv(scalar, scalar, scalar), np.ndarray)
    assert_type(tf.calculate_ppd(scalar), np.ndarray)
    assert_type(tf.calculate_relative_humidity_percent(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_relative_strain_index(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_saturation_vapour_pressure(scalar), np.ndarray)
    assert_type(
        tf.calculate_saturation_vapour_pressure_multiphase(scalar, scalar), np.ndarray
    )
    assert_type(tf.calculate_summer_simmer_index(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_utci(scalar, scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_utci_polynomial(scalar, scalar, scalar, scalar), np.ndarray
    )
    assert_type(tf.calculate_wbgt(scalar, scalar, scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_wbgt_liljegren(
            scalar, scalar, scalar, scalar, scalar, scalar, scalar
        ),
        np.ndarray,
    )
    assert_type(tf.calculate_wbgt_simple(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_wbt(scalar, scalar), np.ndarray)
    assert_type(tf.calculate_wind_chill(scalar, scalar), np.ndarray)
    assert_type(
        tf.calculate_wind_speed_2m_liljegren(scalar, scalar, scalar), np.ndarray
    )
    assert_type(tf.celsius_to_kelvin(scalar), np.ndarray)
    assert_type(tf.fahrenheit_to_celsius(scalar), np.ndarray)
    assert_type(tf.fahrenheit_to_kelvin(scalar), np.ndarray)
    assert_type(tf.kelvin_to_celsius(scalar), np.ndarray)
    assert_type(tf.kelvin_to_fahrenheit(scalar), np.ndarray)
    assert_type(tf.scale_windspeed(scalar, scalar), np.ndarray)
    assert_type(excess_heat.acclimatisation_index(scalar, scalar), np.ndarray)
    assert_type(excess_heat.daily_mean_temperature(scalar, scalar), np.ndarray)
    assert_type(excess_heat.excess_cold_factor(scalar, scalar), np.ndarray)
    assert_type(excess_heat.excess_heat_factor(scalar, scalar), np.ndarray)
    assert_type(excess_heat.heatwave_severity(scalar, scalar), np.ndarray)
    assert_type(excess_heat.significance_index(scalar, scalar), np.ndarray)
    assert_type(
        approximations.approximate_fdir_disc(scalar, scalar, scalar), np.ndarray
    )
    assert_type(approximations.approximate_fdir_erbs(scalar, scalar), np.ndarray)
    assert_type(approximations.earth_sun_distance_factor(scalar), np.ndarray)


def accepts_list(values: list[float]) -> None:
    assert_type(tf.approximate_dsrp(values, values), np.ndarray)
    assert_type(tf.calculate_apparent_temperature(values, values, values), np.ndarray)
    assert_type(
        tf.calculate_apparent_temperature_radiation(values, values, values, values),
        np.ndarray,
    )
    assert_type(tf.calculate_bgt(values, values, values), np.ndarray)
    assert_type(
        tf.calculate_dew_point_from_relative_humidity(values, values), np.ndarray
    )
    assert_type(tf.calculate_discomfort_index(values, values), np.ndarray)
    assert_type(tf.calculate_excess_cold_factor(values, values), np.ndarray)
    assert_type(tf.calculate_excess_heat_factor(values, values), np.ndarray)
    assert_type(tf.calculate_heat_force(values), np.ndarray)
    assert_type(tf.calculate_heat_index_adjusted(values, values), np.ndarray)
    assert_type(tf.calculate_heat_index_simplified(values, values), np.ndarray)
    assert_type(tf.calculate_humidex(values, values), np.ndarray)
    assert_type(
        tf.calculate_mean_radiant_temperature(
            values, values, values, values, values, values, values
        ),
        np.ndarray,
    )
    assert_type(tf.calculate_mrt_from_bgt(values, values, values), np.ndarray)
    assert_type(tf.calculate_nonsaturation_vapour_pressure(values, values), np.ndarray)
    assert_type(
        tf.calculate_normal_effective_temperature(values, values, values), np.ndarray
    )
    assert_type(tf.calculate_pmv(values, values, values), np.ndarray)
    assert_type(tf.calculate_ppd(values), np.ndarray)
    assert_type(tf.calculate_relative_humidity_percent(values, values), np.ndarray)
    assert_type(tf.calculate_relative_strain_index(values, values), np.ndarray)
    assert_type(tf.calculate_saturation_vapour_pressure(values), np.ndarray)
    assert_type(
        tf.calculate_saturation_vapour_pressure_multiphase(values, values), np.ndarray
    )
    assert_type(tf.calculate_summer_simmer_index(values, values), np.ndarray)
    assert_type(tf.calculate_utci(values, values, values), np.ndarray)
    assert_type(
        tf.calculate_utci_polynomial(values, values, values, values), np.ndarray
    )
    assert_type(tf.calculate_wbgt(values, values, values, values), np.ndarray)
    assert_type(
        tf.calculate_wbgt_liljegren(
            values, values, values, values, values, values, values
        ),
        np.ndarray,
    )
    assert_type(tf.calculate_wbgt_simple(values, values), np.ndarray)
    assert_type(tf.calculate_wbt(values, values), np.ndarray)
    assert_type(tf.calculate_wind_chill(values, values), np.ndarray)
    assert_type(
        tf.calculate_wind_speed_2m_liljegren(values, values, values), np.ndarray
    )
    assert_type(tf.celsius_to_kelvin(values), np.ndarray)
    assert_type(tf.fahrenheit_to_celsius(values), np.ndarray)
    assert_type(tf.fahrenheit_to_kelvin(values), np.ndarray)
    assert_type(tf.kelvin_to_celsius(values), np.ndarray)
    assert_type(tf.kelvin_to_fahrenheit(values), np.ndarray)
    assert_type(tf.scale_windspeed(values, values), np.ndarray)
    assert_type(excess_heat.acclimatisation_index(values, values), np.ndarray)
    assert_type(excess_heat.daily_mean_temperature(values, values), np.ndarray)
    assert_type(excess_heat.excess_cold_factor(values, values), np.ndarray)
    assert_type(excess_heat.excess_heat_factor(values, values), np.ndarray)
    assert_type(excess_heat.heatwave_severity(values, values), np.ndarray)
    assert_type(excess_heat.significance_index(values, values), np.ndarray)
    assert_type(
        approximations.approximate_fdir_disc(values, values, values), np.ndarray
    )
    assert_type(approximations.approximate_fdir_erbs(values, values), np.ndarray)
    assert_type(approximations.earth_sun_distance_factor(values), np.ndarray)


def accepts_array(array: np.ndarray) -> None:
    assert_type(tf.approximate_dsrp(array, array), np.ndarray)
    assert_type(tf.calculate_apparent_temperature(array, array, array), np.ndarray)
    assert_type(
        tf.calculate_apparent_temperature_radiation(array, array, array, array),
        np.ndarray,
    )
    assert_type(tf.calculate_bgt(array, array, array), np.ndarray)
    assert_type(tf.calculate_dew_point_from_relative_humidity(array, array), np.ndarray)
    assert_type(tf.calculate_discomfort_index(array, array), np.ndarray)
    assert_type(tf.calculate_excess_cold_factor(array, array), np.ndarray)
    assert_type(tf.calculate_excess_heat_factor(array, array), np.ndarray)
    assert_type(tf.calculate_heat_force(array), np.ndarray)
    assert_type(tf.calculate_heat_index_adjusted(array, array), np.ndarray)
    assert_type(tf.calculate_heat_index_simplified(array, array), np.ndarray)
    assert_type(tf.calculate_humidex(array, array), np.ndarray)
    assert_type(
        tf.calculate_mean_radiant_temperature(
            array, array, array, array, array, array, array
        ),
        np.ndarray,
    )
    assert_type(tf.calculate_mrt_from_bgt(array, array, array), np.ndarray)
    assert_type(tf.calculate_nonsaturation_vapour_pressure(array, array), np.ndarray)
    assert_type(
        tf.calculate_normal_effective_temperature(array, array, array), np.ndarray
    )
    assert_type(tf.calculate_pmv(array, array, array), np.ndarray)
    assert_type(tf.calculate_ppd(array), np.ndarray)
    assert_type(tf.calculate_relative_humidity_percent(array, array), np.ndarray)
    assert_type(tf.calculate_relative_strain_index(array, array), np.ndarray)
    assert_type(tf.calculate_saturation_vapour_pressure(array), np.ndarray)
    assert_type(
        tf.calculate_saturation_vapour_pressure_multiphase(array, array), np.ndarray
    )
    assert_type(tf.calculate_summer_simmer_index(array, array), np.ndarray)
    assert_type(tf.calculate_utci(array, array, array), np.ndarray)
    assert_type(tf.calculate_utci_polynomial(array, array, array, array), np.ndarray)
    assert_type(tf.calculate_wbgt(array, array, array, array), np.ndarray)
    assert_type(
        tf.calculate_wbgt_liljegren(array, array, array, array, array, array, array),
        np.ndarray,
    )
    assert_type(tf.calculate_wbgt_simple(array, array), np.ndarray)
    assert_type(tf.calculate_wbt(array, array), np.ndarray)
    assert_type(tf.calculate_wind_chill(array, array), np.ndarray)
    assert_type(tf.calculate_wind_speed_2m_liljegren(array, array, array), np.ndarray)
    assert_type(tf.celsius_to_kelvin(array), np.ndarray)
    assert_type(tf.fahrenheit_to_celsius(array), np.ndarray)
    assert_type(tf.fahrenheit_to_kelvin(array), np.ndarray)
    assert_type(tf.kelvin_to_celsius(array), np.ndarray)
    assert_type(tf.kelvin_to_fahrenheit(array), np.ndarray)
    assert_type(tf.scale_windspeed(array, array), np.ndarray)
    assert_type(excess_heat.acclimatisation_index(array, array), np.ndarray)
    assert_type(excess_heat.daily_mean_temperature(array, array), np.ndarray)
    assert_type(excess_heat.excess_cold_factor(array, array), np.ndarray)
    assert_type(excess_heat.excess_heat_factor(array, array), np.ndarray)
    assert_type(excess_heat.heatwave_severity(array, array), np.ndarray)
    assert_type(excess_heat.significance_index(array, array), np.ndarray)
    assert_type(approximations.approximate_fdir_disc(array, array, array), np.ndarray)
    assert_type(approximations.approximate_fdir_erbs(array, array), np.ndarray)
    assert_type(approximations.earth_sun_distance_factor(array), np.ndarray)
