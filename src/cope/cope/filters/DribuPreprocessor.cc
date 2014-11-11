/// @file   DribuPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/DribuPreprocessor.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<DribuPreprocessor> factory("dribu"); }

DribuPreprocessor::DribuPreprocessor(const odb::MetaData& metaData)
  : whitelist_(),
    errorStatistics_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    anemometerHeightAssigner_(metaData),
    barometerHeightAssigner_(metaData),
    verticalCoordinateAssigner_(metaData),
    biasCorrector_(metaData),
    windComponentsAssigner_(metaData),
    prescribedObsErrorAssigner_(metaData, errorStatistics_),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& DribuPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    anemometerHeightAssigner_(report);
    barometerHeightAssigner_(report);
    verticalCoordinateAssigner_(report);
    biasCorrector_(report);
    windComponentsAssigner_(report);
    prescribedObsErrorAssigner_(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

} // namespace cope
