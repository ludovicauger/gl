/// @file   LandSynopPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/LandSynopPreprocessor.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<LandSynopPreprocessor> factory("landsynop"); }

LandSynopPreprocessor::LandSynopPreprocessor(const odb::MetaData& metaData)
  : whitelist_(),
    errorStatistics_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    verticalCoordinateAssigner_(metaData),
    biasCorrector_(metaData),
    windComponentsAssigner_(metaData),
    prescribedObsErrorAssigner_(metaData, errorStatistics_),
    relativeHumidityAssigner_(metaData),
    precipitationSplitter_(metaData),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& LandSynopPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    verticalCoordinateAssigner_(report);
    biasCorrector_(report);
    windComponentsAssigner_(report);
    prescribedObsErrorAssigner_(report);
    relativeHumidityAssigner_(report);
    precipitationSplitter_(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

} // namespace cope
