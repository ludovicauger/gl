/// @file   ReportStatus.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_columns_ReportStatus_H
#define cope_columns_ReportStatus_H

namespace cope {

/// Describes @c report_status column.
/// @ingroup columns

class ReportStatus
{
public:
    enum Flag
    {
        ACTIVE       = 0x01, ///< Marks active observation.
        PASSIVE      = 0x02, ///< Marks passive observation.
        REJECTED     = 0x04, ///< Marks rejected observation.
        BLACKLISTED  = 0x08, ///< Marks blacklisted observation.
        MONTHLY      = 0x10, ///< The observation was marked as blaclisted in the montly monitoring part of blacklist.
        CONSTANT     = 0x20, ///< The observation was marked as blaclisted in the constant part of blacklist.
        EXPERIMENTAL = 0x40, ///< The observation was marked as blaclisted in the experimental part of blacklist.
        WHITELISTED  = 0x80, ///< Marks whitelisted (un-blacklisted) observation.
    };

    /// Returns the column name.
    static const char* columnName() { return "report_status"; }
};

} // namespace cope

#endif // cope_columns_ReportStatus_H
