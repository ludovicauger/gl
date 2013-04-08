/// @file   GeoPoint.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_GeoPoint_H
#define cope_utils_GeoPoint_H

namespace cope {
namespace utils {

/*! A geographic location defined by latitude, longitude and (optionally) altitude.
 * 
 *  @see GeoArea
 *  @ingroup utils
 */
class GeoPoint
{
public:
    /// Creates a new GeoPoint object given its @p latitude, @p longitude
    /// and (optionally) @p altitude.
    GeoPoint(double latitude, double longitude, double altitude = 0.0);

    /// Creates a new copy from @p other GeoPoint object.
    GeoPoint(const GeoPoint& other);

    /// Destroys GeoPoint object.
    ~GeoPoint();

    /// Copies @p other GeoPoint object.
    GeoPoint& operator=(const GeoPoint& other);

    /// Returns @c true if two GeoPoints are equal.
    bool operator==(const GeoPoint& other) const;

    /// Returns @c true if two GeoPoints are not equal.
    bool operator!=(const GeoPoint& other) const;

    /// Returns GeoPoint's latitude in degrees.
    double latitude() const { return latitude_; }

    /// Returns GeoPoint's longitude in degrees.
    double longitude() const { return longitude_; }

    /// Returns GeoPoint's altitude in meters.
    double altitude() const { return altitude_; }

private:
    double latitude_;
    double longitude_;
    double altitude_;
};

} // namespace utils
} // namespace cope

#endif // cope_utils_GeoPoint_H
