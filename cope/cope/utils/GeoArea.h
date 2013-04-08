/// @file   cope/utils/GeoArea.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_GeoArea_H
#define cope_utils_GeoArea_H

namespace cope {
namespace utils {

class GeoPoint;

/*! This class provides convenient handling of geographical areas.
 * 
 *  Geographical area is defined by latitude and longitude coordinates of
 *  the North-West and the South-East corner.
 * 
 *  @see GeoPoint
 *  @ingroup utils
 */
class GeoArea
{
public:
    /// Creates a new GeoArea object given the @p north, @p west, @p south and
    /// @p east coordinates.
    GeoArea(double north, double west, double south, double east);

    /// Creates a new GeoArea object given the @p northWest and @p southEast
    /// corner point.
    GeoArea(const GeoPoint& northWest, const GeoPoint& southEast);

    /// Creates a new copy of GeoArea object from @p other GeoArea object.
    GeoArea(const GeoArea& other);

    /// Destroys GeoArea object.
    ~GeoArea();

    /// Copies @p other GeoArea object.
    GeoArea& operator=(const GeoArea& other);

    /// Returns @c true if two areas compare equal.
    bool operator==(const GeoArea& other) const;

    /// Returns @c true if two areas do not compare equal.
    bool operator!=(const GeoArea& other) const;

    /// Returns @c true if the GeoArea object contains point given by @p lat
    /// and @p lon coordinate.
    bool contains(double lat, double lon) const;

    /// Returns @c true if the GeoArea object contains given @p point.
    bool contains(const GeoPoint& point) const;

    /// Returns width of the GeoArea in degrees.
    double width() const;

    /// Returns height of the GeoArea in degrees.
    double height() const;

    /// Returns @c true if the area is empty.
    /// The GeoArea is considered to be empty if either its width or its height
    /// is zero.
    bool isEmpty() const;

private:
    double north_;
    double west_;
    double south_;
    double east_;
};

} // namespace utils
} // namespace cope

#endif // cope_utils_GeoArea_H
