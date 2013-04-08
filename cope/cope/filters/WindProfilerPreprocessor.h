/// @file   WindProfilerPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_WindProfilerPreprocessor_H
#define cope_filters_WindProfilerPreprocessor_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Accessors.h"
#include "cope/filters/EuroProfilerPreprocessor.h"
#include "cope/filters/AmericanWindProfilerPreprocessor.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Preprocesses wind profiler observation reports.
/// @ingroup filters

class WindProfilerPreprocessor : public ReportFilter
{
    typedef EntryMaker<ObsTypeAccessor, CodeTypeAccessor> Entry;
public:
    WindProfilerPreprocessor(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    Entry entry_;
    EuroProfilerPreprocessor ewp_;
    AmericanWindProfilerPreprocessor awp_;
};

} // namespace cope

#endif // cope_filters_WindProfilerPreprocessor_H
