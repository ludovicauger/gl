/// @file   InstrumentType.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_InstrumentType_H
#define cope_columns_InstrumentType_H

namespace cope {

/// Describes @c instrument_type column.
/// @ingroup columns

class InstrumentType
{
public:
    enum Code {
        SYNOP = 32,
        AIREP = 23,
        SATOB_GEOS = 60,
        SATOB_METEOSAT = 62,
        SATOB_INDIAN = 63,
        SATOB_JAPAN = 68,
    };

    /// Returns the column name.
    static const char* columnName() { return "instrument_type"; }
};

} // namespace cope

#endif // cope_columns_InstrumentType_H
