/// @file   LandSynopPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_LandSynopPreprocessor_H
#define cope_filters_LandSynopPreprocessor_H

#include "cope/core/Report.h"
#include "cope/core/ReportFilter.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/LandSynopVerticalCoordinateAssigner.h"
#include "cope/filters/BiasCorrector.h"
#include "cope/filters/WindComponentsAssigner.h"
#include "cope/filters/PrescribedObsErrorAssigner.h"
#include "cope/filters/RelativeHumidityAssigner.h"
#include "cope/filters/PrecipitationSplitter.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses LAND-SYNOP observation reports.
/// @ingroup filters

class LandSynopPreprocessor : public ReportFilter
{
public:
    LandSynopPreprocessor(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    Whitelist whitelist_;
    ErrorStatistics errorStatistics_;
    InitialValidator initialValidator_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    LandSynopVerticalCoordinateAssigner verticalCoordinateAssigner_;
    BiasCorrector biasCorrector_;
    WindComponentsAssigner windComponentsAssigner_;
    PrescribedObsErrorAssigner prescribedObsErrorAssigner_;
    RelativeHumidityAssigner relativeHumidityAssigner_;
    PrecipitationSplitter precipitationSplitter_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_LandSynopPreprocessor_H
