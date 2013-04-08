/// @file   VerticalCoordinateType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_VerticalCoordinateType_H
#define cope_columns_VerticalCoordinateType_H

namespace cope {

/*! Describes @c vertco_type column.
   
    @todo The meaning of @c GEOPOTENTIAL_HEIGHT code is inconsistent among
    different observation types (e.g. for AIREP observations it means altitude,
    for land SYNOP it means geopotential height and for wind profilers it means
    height above surface). The proposed solution would be to introduce @c ALTITUDE,
    @c GEOPOTENTIAL and @c HEIGHT codes to clearly distinguish the vertical coordinate type.
   
    @ingroup columns
*/
class VerticalCoordinateType
{
public:
    enum Code
    {
        PRESSURE = 1,
        GEOPOTENTIAL_HEIGHT = 2,
        TOVS_CHANNEL = 3,
        SCAT_CHANNEL = 4,
        MODEL_LEVEL = 5,
        IMPACT_PARAMETER = 6,
        CHANNEL_NUMBER = 7,
        CHANNEL_WAVELENGTH = 8,
        CHANNEL_FREQUENCY = 9,
    };

    /// Returns the column name.
    static const char* columnName() { return "vertco_type"; }
};

} // namespace cope

#endif // cope_columns_VerticalCoordinateType_H
