/// @file   MetarPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/MetarPreprocessor.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<MetarPreprocessor> factory("metar"); }

MetarPreprocessor::MetarPreprocessor(const odb::MetaData& metaData)
  : whitelist_(),
    errorStatistics_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    verticalCoordinateAssigner_(metaData),
    windComponentsAssigner_(metaData),
    prescribedObsErrorAssigner_(metaData, errorStatistics_),
    biasCorrector_(metaData),
    relativeHumidityAssigner_(metaData),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& MetarPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    verticalCoordinateAssigner_(report);
    windComponentsAssigner_(report);
    prescribedObsErrorAssigner_(report);
    biasCorrector_(report);
    relativeHumidityAssigner_(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

} // namespace cope
