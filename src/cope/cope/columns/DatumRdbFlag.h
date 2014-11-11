/// @file   DatumRdbFlag.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_DatumRdbFlag_H
#define cope_columns_DatumRdbFlag_H

namespace cope {

/// Describes @c datum_rdbflag column.
/// @ingroup columns

class DatumRdbFlag
{
public:
    enum Flag
    {
        HUMAN_SUBSTITUTION     = (1 << 0),
        SOFTWARE_SUBSTITUTION  = (1 << 1),
        OVERRIDEN              = (1 << 2),
        PROBABLY_CORRECT       = (1 << 3),
        PROBABLY_INCORRECT     = (2 << 3),
        INCORRECT              = (3 << 3),
        SET_BY_HUMAN           = (1 << 5),
        WAS_PROBABLY_CORRECT   = (1 << 6),
        WAS_PROBABLY_INCORRECT = (2 << 6),
        WAS_INCORRECT          = (3 << 6),
        USED_BY_PREVIOUS_ANALYSIS = (1 << 8),
    };

    enum Offset
    {
        VERTICAL_COORDINATE_OFFSET = 0,
        VARIABLE_OFFSET = 15,
    };

    enum Mask
    {
        VERTICAL_COORDINATE_MASK = 0x1C,
        VARIABLE_MASK = 0x1C << 15,
    };

    /// Returns the column name.
    static const char* columnName() { return "datum_rdbflag"; }
};

} // namespace cope

#endif // cope_columns_DatumRdbFlag_H
