/// @file   cope/columns/GeoArea.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_GeoArea_H
#define cope_columns_GeoArea_H

namespace cope {

/// Describes codes of different geographical areas.
///
/// @note Codes provided by this class are not valid ODB codes. They are provided
/// just for convenience to allow having GeoAreaLookupTable which is necessary for
/// ErrorStatistics class.
/// @ingroup columns

class GeoArea
{
public:
    enum Code
    {
        GLOBAL = 0,
        NORTH_AMERICA_AND_EUROPE = 1,
        AFRICA_ARABIA_AND_SOUTH_AMERICA = 2,
        REST = 3,
    };
};

} // namespace cope

#endif // cope_columns_GeoArea_H
