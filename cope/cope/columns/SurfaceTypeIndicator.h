/// @file   SurfaceTypeIndicator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_SurfaceTypeIndicator_H
#define cope_columns_SurfaceTypeIndicator_H

namespace cope {

/// Describes @c surface_type_indicator column.
/// @ingroup columns

class SurfaceTypeIndicator
{
public:
    enum Code
    {
        LAND = 0,
        OCEAN = 5,
        COAST = 6,
        DESERT = 7,
    };

    /// Returns the column name.
    static const char* columnName() { return "surface_type_indicator"; }
};

} // namespace cope

#endif // cope_columns_SurfaceTypeIndicator_H
