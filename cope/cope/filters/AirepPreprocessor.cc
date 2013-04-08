/// @file   AirepPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/AirepPreprocessor.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<AirepPreprocessor> factory("airep"); }

AirepPreprocessor::AirepPreprocessor(const odb::MetaData& metaData)
  : whitelist_(),
    errorStatistics_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    heightToPressureConverter_(metaData),
    windComponentsAssigner_(metaData),
    prescribedObsErrorAssigner_(metaData, errorStatistics_),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& AirepPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    heightToPressureConverter_(report);
    windComponentsAssigner_(report);
    prescribedObsErrorAssigner_(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

} // namespace cope
