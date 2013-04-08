/// @file   AmericanWindProfilerPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/AmericanWindProfilerPreprocessor.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<AmericanWindProfilerPreprocessor> factory("awp"); }

AmericanWindProfilerPreprocessor::AmericanWindProfilerPreprocessor(const odb::MetaData& metaData)
  : whitelist_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    verticalCoordinateAssigner_(metaData),
    prescribedObsErrorAssigner_(metaData),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& AmericanWindProfilerPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    verticalCoordinateAssigner_(report);
    prescribedObsErrorAssigner_(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

} // namespace cope
