/// @file   AlduchovEskridge1996.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/meteo/AlduchovEskridge1996.h"
#include "cope/meteo/constants.h"

namespace cope {

const double AlduchovEskridge1996::a1 = 611.21 * GAS_CONSTANT_OF_DRY_AIR / GAS_CONSTANT_OF_WATER_VAPOUR;
const double AlduchovEskridge1996::a3 = 22.587;
const double AlduchovEskridge1996::a4 = -20.7;
const double AlduchovEskridge1996::To = TRIPLE_POINT_TEMPERATURE;

} // namespace cope
