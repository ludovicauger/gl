/// @file   WindProfilerCodeTypeModifier.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_WindProfilerCodeTypeModifier_H
#define cope_filters_WindProfilerCodeTypeModifier_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

/// Modifies codetype of wind profiler reports.
/// @ingroup filters

class WindProfilerCodeTypeModifier : public ReportFilter
{
    typedef EntryMaker<StationIdAccessor, CodeTypeAccessor> Entry;
public:
    WindProfilerCodeTypeModifier(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings);
    Report& operator()(Report& report);

private:
    static void modifyCodeType(Entry& entry);
    static bool stationIdToNumber(const char* stationId, int& number);

    Entry entry_;
};

} // namespace cope

#endif // cope_filters_WindProfilerCodeTypeModifier_H
