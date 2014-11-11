/// @file   Buck1981.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/meteo/Buck1981.h"
#include "cope/meteo/constants.h"

namespace cope {

const double Buck1981::a1 = 611.21 * GAS_CONSTANT_OF_DRY_AIR / GAS_CONSTANT_OF_WATER_VAPOUR;
const double Buck1981::a3 = 17.502;
const double Buck1981::a4 = 32.19;
const double Buck1981::To = TRIPLE_POINT_TEMPERATURE;

} // namespace cope
