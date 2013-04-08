/// @file   GeoPoint.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/GeoPoint.h"

#include "Exceptions.h"

namespace cope {
namespace utils {

GeoPoint::GeoPoint(double latitude, double longitude, double altitude)
  : latitude_(latitude),
    longitude_(longitude),
    altitude_(altitude)
{
    ASSERT("Latitude out of range!" && latitude <= 90.0 && latitude >= -90.0);
    ASSERT("Longitude out of range!" && longitude >= -180.0 && longitude <= 180.0);
}

GeoPoint::~GeoPoint()
{}

GeoPoint::GeoPoint(const GeoPoint& other)
  : latitude_(other.latitude_),
    longitude_(other.longitude_),
    altitude_(other.altitude_)
{}

GeoPoint& GeoPoint::operator=(const GeoPoint& other)
{
    if (this == &other)
        return *this;

    latitude_ = other.latitude_;
    longitude_ = other.longitude_;
    altitude_ = other.altitude_;

    return *this;
}

bool GeoPoint::operator==(const GeoPoint& other) const
{
    if (this == &other)
        return true;

    return (latitude_ == other.latitude_) &&
           (longitude_ == other.longitude_) &&
           (altitude_ == other.altitude_);
}

bool GeoPoint::operator!=(const GeoPoint& other) const
{
    return !(*this == other);
}

} // namespace utils
} // namespace cope
