/// @file   SolarElevationAngle.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/meteo/SolarElevationAngle.h"

#include <cmath>

double SolarElevationAngle::operator()(int month, int day, int hour, double lat, double lon) const
{
    lat = lat * degToRad;
    lon = lon * degToRad;

    const double dayOfYear = double(month) * 30.44 + double(day) - 31.44;
    const double season = twoPi * (dayOfYear + 9.5) / 365.25;
    const double cosSeason = cos(season);
    const double delta = -degToRad * 23.5 * cosSeason;
    const double sinLat = sin(lat);
    const double cosLat = cos(lat);
    const double omega = (twoPi * hour / 24.0) + (lon - pi);
    const double cosOmega = cos(omega);
    const double sine = sin(delta) * sinLat + cos(delta) * cosLat * cosOmega;

    return asin(sine) * 180.0 / pi;
}

const double SolarElevationAngle::pi = 2.0 * asin(1.0);
const double SolarElevationAngle::twoPi = 4.0 * asin(1.0);
const double SolarElevationAngle::degToRad = asin(1.0) / 90.0;
