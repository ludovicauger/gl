/// @file   IcaoStandardAtmosphere.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/meteo/IcaoStandardAtmosphere.h"

#include <cmath>
#include "Exceptions.h"

namespace cope {

const double IcaoStandardAtmosphere::REFERENCE_PRESSURE = 101325.0;
const double IcaoStandardAtmosphere::REFERENCE_TEMPERATURE = 288.15;
const double IcaoStandardAtmosphere::REFERENCE_HEIGHT = 0.0;
const double IcaoStandardAtmosphere::PRESSURE_AT_11KM = 22654.7172;
const double IcaoStandardAtmosphere::TEMPERATURE_AT_11KM = 216.65;
const double IcaoStandardAtmosphere::HEIGHT_AT_11KM = 11000.0;
const double IcaoStandardAtmosphere::LAPSE_RATE = 0.0065;
const double IcaoStandardAtmosphere::A = 5.252368255329;
const double IcaoStandardAtmosphere::B = 44330.769230769;
const double IcaoStandardAtmosphere::C = 0.000157583169442;

IcaoStandardAtmosphere::IcaoStandardAtmosphere() {}

IcaoStandardAtmosphere::~IcaoStandardAtmosphere() {}

double IcaoStandardAtmosphere::pressureAtHeight(double height)
{
    return

    (height == REFERENCE_HEIGHT)
        ? REFERENCE_PRESSURE
        :
    (height <= HEIGHT_AT_11KM)
        ? REFERENCE_PRESSURE * pow(1.0 - height / B, A)
        : PRESSURE_AT_11KM * exp(-C * (height - HEIGHT_AT_11KM));
}

double IcaoStandardAtmosphere::heightAtPressure(double pressure)
{
    ASSERT(pressure >= 0.0);

    return

    (pressure >= PRESSURE_AT_11KM)
        ? (1.0 - pow(pressure / REFERENCE_PRESSURE, 1.0 / A)) * B
        : -1.0 / C * log(pressure / PRESSURE_AT_11KM) + HEIGHT_AT_11KM;
}

double IcaoStandardAtmosphere::temperatureAtHeight(double height)
{
    return

    (height == REFERENCE_HEIGHT)
        ? REFERENCE_TEMPERATURE
        :
    (height < HEIGHT_AT_11KM)
        ? REFERENCE_TEMPERATURE - LAPSE_RATE * height
        : TEMPERATURE_AT_11KM;
}

double IcaoStandardAtmosphere::temperatureAtPressure(double pressure)
{
    return

    (pressure > PRESSURE_AT_11KM)
        ? temperatureAtHeight(heightAtPressure(pressure))
        : TEMPERATURE_AT_11KM;
}

} // namespace cope
