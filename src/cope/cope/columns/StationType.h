/// @file   StationType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_StationType_H
#define cope_columns_StationType_H

namespace cope {

/// Describes @c station_type column.
/// @todo Find out the meaning of @c station_type code 1. Is it MANUAL?
/// @ingroup columns

class StationType
{
public:
    enum Code
    {
        AUTOMATIC = 0,
        TODO = 1,
    };

    /// Returns the column name.
    static const char* columnName() { return "station_type"; }
};

} // namespace cope

#endif // cope_columns_StationType_H
