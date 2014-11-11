/// @file   cope/meteo/constants.h
/// Collection of meteorological constants.
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_constants_H
#define cope_meteo_constants_H

#include <cmath>

namespace cope {

const double PI = 2.0 * ::asin(1.0);
const double ONE_OVER_PI = 1.0 / PI;
const double DEGREES_TO_RADIANS = PI / 180.0;
const double RADIANS_TO_DEGREES = 180.0 / PI;
const double GRAVITY = 9.80665;
const double DAYS_PER_YEAR = 365.2425;
const double HOURS_PER_DAY = 24.0;
const double MINUTES_PER_HOUR = 60.0;
const double SECONDS_PER_MINUTE = 60.0;
const double BOLTZMANN_CONSTANT = 1.380658e-23;
const double AVOGADRO_CONSTANT = 6.0221367e+23;
const double GAS_CONSTANT = BOLTZMANN_CONSTANT * AVOGADRO_CONSTANT;
const double MOLAR_MASS_OF_DRY_AIR = 28.9644;
const double MOLAR_MASS_OF_WATER_VAPOUR = 18.0153;
const double GAS_CONSTANT_OF_DRY_AIR = 1000.0 * GAS_CONSTANT / MOLAR_MASS_OF_DRY_AIR;
const double GAS_CONSTANT_OF_WATER_VAPOUR = 1000.0 * GAS_CONSTANT / MOLAR_MASS_OF_WATER_VAPOUR;
const double TRIPLE_POINT_TEMPERATURE = 273.16;

} // namespace cope

#endif // cope_meteo_constants_H
