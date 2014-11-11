/// @file   GeoArea.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/GeoArea.h"
#include "Exceptions.h"
#include "cope/utils/GeoPoint.h"

namespace cope {
namespace utils {

GeoArea::GeoArea(double north, double west, double south, double east)
  : north_(north),
    west_(west),
    south_(south),
    east_(east)
{
    ASSERT("North latitude out of range!" && north <= 90.0 && north >= -90.0);
    ASSERT("West longitude out of range!" && west >= -180.0 && west <= 180.0);
    ASSERT("South latitude out of range!" && south <= 90.0 && south >= -90.0);
    ASSERT("East longitude out of range!" && east >= -180.0 && east <= 180.0);
}

GeoArea::GeoArea(const GeoPoint& northWest, const GeoPoint& southEast)
  : north_(northWest.latitude()),
    west_(northWest.longitude()),
    south_(southEast.latitude()),
    east_(southEast.longitude())
{}

GeoArea::~GeoArea()
{}

GeoArea::GeoArea(const GeoArea& other)
  : north_(other.north_),
    west_(other.west_),
    south_(other.south_),
    east_(other.east_)
{}

GeoArea& GeoArea::operator=(const GeoArea& other)
{
    if (this == &other)
        return *this;

    north_ = other.north_;
    west_ = other.west_;
    south_ = other.south_;
    east_ = other.east_;

    return *this;
}

bool GeoArea::operator==(const GeoArea& other) const
{
    if (this == &other)
        return true;

    return (other.north_ == north_) && (other.west_ == west_) &&
           (other.south_ == south_) && (other.east_ == east_);
}

bool GeoArea::operator!=(const GeoArea& other) const
{
    return !(*this == other);
}

bool GeoArea::contains(double lat, double lon) const
{
    ASSERT("Latitude out of range!" && lat <= 90.0 && lat >= -90.0);
    ASSERT("Longitude out of range!" && lon >= -180.0 && lon <= 180.0);

    if (north_ > south_)
    {
        if (lat <= north_ && lat >= south_)
        {
            if (west_ < east_)
                return (lon >= west_ && lon <= east_);
            else if (west_ > east_)
                return (lon >= west_ || lon <= east_);
        }
    }

    return false;
}

bool GeoArea::contains(const GeoPoint& point) const
{
    return contains(point.latitude(), point.longitude());
}

double GeoArea::width() const
{
    double width = east_ - west_;
    return (width >= 0.0) ? width : width + 360.0;
}

double GeoArea::height() const
{
    return (north_ - south_);
}

bool GeoArea::isEmpty() const
{
    return (width() <= 0.0 || height() <= 0.0);
}

} // namespace utils
} // namespace cope
