/// @file   PressureCode.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_PressureCode_H
#define cope_columns_PressureCode_H

namespace cope {

/// Describes @c ppcode column.
/// @ingroup columns

class PressureCode
{
public:
    enum Code
    {
        SEA_LEVEL_PRESSURE = 0,
        STATION_LEVEL_PRESSURE = 1,
        GEOPOTENTIAL_AT_850HPA = 2,
        GEOPOTENTIAL_AT_700HPA = 3,
        PRESSURE_AT_500GPM = 4,
        PRESSURE_AT_1000GPM = 5,
        PRESSURE_AT_2000GPM = 6,
        PRESSURE_AT_3000GPM = 7,
        PRESSURE_AT_4000GPM = 8,
        GEOPOTENTIAL_AT_900HPA = 9,
        GEOPOTENTIAL_AT_1000HPA = 10,
        GEOPOTENTIAL_AT_500HPA = 11,
        GEOPOTENTIAL_AT_925HPA = 12,
    };

    /// Returns the column name.
    static const char* columnName() { return "ppcode"; }
};

} // namespace cope

#endif // cope_columns_PressureCode_H
