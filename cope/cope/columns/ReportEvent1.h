/// @file   ReportEvent1.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_ReportEvent1_H
#define cope_columns_ReportEvent1_H

namespace cope {

/// Describes @c report_event1 column. 
/// @ingroup columns

class ReportEvent1
{
public:
    enum Flag
    {
        NO_DATA = 0x00000001,
        ALL_DATA_REJECTED = 0x00000002,
        BAD_REPORTING_PRACTICE = 0x00000004,
        REJECTED_DUE_TO_RDB_FLAG = 0x00000008,
        ACTIVATED_DUE_TO_RDB_FLAG = 0x00000010,
        ACTIVATED_BY_WHITELIST = 0x00000020,
        HORIZONTAL_POSITION_OUT_OF_RANGE = 0x00000040,
        VERTICAL_POSITION_OUT_OF_RANGE = 0x00000080,
        TIME_OUT_OF_RANGE = 0x00000100,
        REDUNDANT_REPORT = 0x00000200,
        REPORT_OVER_LAND = 0x00000400,
        REPORT_OVER_SEA = 0x00000800,
        MISSING_STATION_ALTITUDE = 0x00001000,
        MODEL_SURFACE_TOO_FAR_FROM_STATION_ALTITUDE = 0x00002000,
        REPORT_REJECTED_THROUGH_THE_NAMELIST = 0x00004000,
        FAILED_QUALITY_CONTROL = 0x00008000,
    };

    /// Returns the column name.
    static const char* columnName() { return "report_event1"; }
};

} // namespace cope

#endif // cope_columns_ReportEvent1_H
