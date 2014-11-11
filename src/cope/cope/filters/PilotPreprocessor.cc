/// @file   PilotPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/PilotPreprocessor.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace {
    ReportFilterMaker<PilotPreprocessor> factory("pilot");
}

PilotPreprocessor::PilotPreprocessor(const odb::MetaData& metaData)
  : whitelist_(),
    errorStatistics_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    anemometerHeightAssigner_(metaData),
    barometerHeightAssigner_(metaData),
    verticalCoordinateAssigner_(metaData),
    windComponentsAssigner_(metaData),
    prescribedObsErrorAssigner_(metaData, errorStatistics_),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& PilotPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    anemometerHeightAssigner_(report);
    barometerHeightAssigner_(report);
    verticalCoordinateAssigner_(report);
    windComponentsAssigner_(report);
    prescribedObsErrorAssigner_(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

} // namespace cope
