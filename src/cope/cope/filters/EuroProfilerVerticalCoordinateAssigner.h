/// @file   EuroProfilerVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_EuroProfilerVerticalCoordinateAssigner_H
#define cope_filters_EuroProfilerVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

class Report;

/// Assigns vertical coordinate for European wind profiler reports.
/// @ingroup filters

class EuroProfilerVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<StationAltitudeAccessor, ReportStatusAccessor,
            DatumStatusAccessor, VerticalCoordinateTypeAccessor,
            VerticalCoordinateAccessor> Entry;
public:
    EuroProfilerVerticalCoordinateAssigner(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings);
    Report& operator()(Report& report);

private:
    Entry entry_;
};

} // namespace cope

#endif // cope_filters_EuroProfilerVerticalCoordinateAssigner_H
