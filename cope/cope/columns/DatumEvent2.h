/// @file   DatumEvent2.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_DatumEvent2_H
#define cope_columns_DatumEvent2_H

namespace cope {

/// Describes @c datum_event2 column. 
/// @warning Not complete.
/// @ingroup columns

class DatumEvent2
{
public:
    enum Flag
    {
        BIAS_CORRECTED_VALUE = (1 << 0),
    };

    /// Returns the column name.
    static const char* columnName() { return "datum_event2"; }
};

} // namespace cope

#endif // cope_columns_DatumEvent2_H
