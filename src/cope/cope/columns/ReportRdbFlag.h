/// @file   ReportRdbFlag.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_ReportRdbFlag_H
#define cope_columns_ReportRdbFlag_H

namespace cope {

/*! Describes @c report_rdbflag column.
 * 
 *  Report RDB flags are divided into 5 groups: latitude, longitude, date,
 *  time and altitude. Each of these groups consists of 6 bits holding
 *  various quality flags.
 * 
 *  @ingroup columns
 */
class ReportRdbFlag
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
    };

    enum Offset
    {
        LATITUDE_OFFSET  = 0,
        LONGITUDE_OFFSET = 6,
        DATE_OFFSET      = 12,
        TIME_OFFSET      = 18,
        ALTITUDE_OFFSET  = 24,
    };

    enum Mask
    {
        LATITUDE_MASK  = (32 << LATITUDE_OFFSET),
        LONGITUDE_MASK = (32 << LONGITUDE_OFFSET),
        DATE_MASK      = (32 << DATE_OFFSET),
        TIME_MASK      = (32 << TIME_OFFSET),
        ALTITUDE_MASK  = (32 << ALTITUDE_OFFSET),
    };

    /// Returns the column name.
    static const char* columnName() { return "report_rdbflag"; }
};

} // namespace cope

#endif // cope_columns_ReportRdbFlag_H
