/// @file   ReportFilter.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportFilter_H
#define cope_core_ReportFilter_H

#include "cope/utils/Settings.h"

namespace cope {

class Report;

/// Abstract base class for report filters.
/// @ingroup core

class ReportFilter
{
public:
    ReportFilter() {}
    virtual ~ReportFilter() {}

    /// Applies filter to the given @p report.
    virtual Report& operator()(Report& report) = 0;

    /// Loads filter @p settings.
    virtual void loadSettings(const Settings& settings) {};
};

} // namespace cope

#endif // cope_core_ReportFilter_H
