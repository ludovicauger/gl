/// @file   BufrType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_BufrType_H
#define cope_columns_BufrType_H

namespace cope {

/// Describes @c bufrtype column.
/// @ingroup columns

class BufrType
{
public:
    enum Code {
        LAND_SURFACE = 0,
        SEA_SURFACE = 1,
        UPPER_AIR_SOUNDING = 2,
        SATELLITE_SOUNDING = 3,
        AIREP = 4,
        SATOB = 5,
        GROUND_BASED_RADAR = 6,
        ERS_SSMI_SCAT = 12,
        RADIANCE = 21,
        SMOS = 20,
        PAOB = 253,
    };

    /// Returns the column name.
    static const char* columnName() { return "bufrtype"; }
};

} // namespace cope

#endif // cope_columns_BufrType_H
