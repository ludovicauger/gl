/// @file   AmericanProfilerVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_AmericanProfilerVerticalCoordinateAssigner_H
#define cope_filters_AmericanProfilerVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

class Report;

/// Assigns vertical coordinate of American wind profiler reports.
/// @ingroup filters

class AmericanProfilerVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<LevelAccessor, ReportRdbFlagAccessor,
            VerticalCoordinateAccessor, VerticalCoordinateTypeAccessor,
            DatumStatusAccessor, DatumRdbFlagAccessor,
            StationAltitudeAccessor, CodeTypeAccessor> Entry;
public:
    AmericanProfilerVerticalCoordinateAssigner(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    static void setLevel(Entry& entry);
    static void assignVerticalCoordinate(Entry& entry);
    static void validate(Entry& entry);

    Entry entry_;
};

} // namespace cope

#endif // cope_filters_AmericanProfilerVerticalCoordinateAssigner_H
