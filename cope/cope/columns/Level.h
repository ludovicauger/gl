/// @file   Level.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_Level_H
#define cope_columns_Level_H

namespace cope {

/// Describes @c level column.
/// @ingroup columns

class Level
{
public:
    enum Flag
    {
        MAXIMUM_WIND = 0x0001,
        TROPOPAUSE = 0x0002,
        D_PART = 0x0004,
        C_PART = 0x0008,
        B_PART = 0x0010,
        A_PART = 0x0020,
        SURFACE = 0x0040,
        SIGNIFICANT_WIND = 0x0080,
        SIGNIFICANT_TEMPERATURE = 0x0100,
    };

    /// Returns the column name.
    static const char* columnName() { return "level"; }
};

} // namespace cope

#endif // cope_columns_Level_H
