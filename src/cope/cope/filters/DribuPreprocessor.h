/// @file   DribuPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_DribuPreprocessor_H
#define cope_filters_DribuPreprocessor_H

#include "cope/core/Report.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/AnemometerHeightAssigner.h"
#include "cope/filters/BarometerHeightAssigner.h"
#include "cope/filters/DribuVerticalCoordinateAssigner.h"
#include "cope/filters/BiasCorrector.h"
#include "cope/filters/WindComponentsAssigner.h"
#include "cope/filters/PrescribedObsErrorAssigner.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses DRIBU observation reports.
/// @ingroup filters

class DribuPreprocessor : public ReportFilter
{
public:
    DribuPreprocessor(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    Whitelist whitelist_;
    ErrorStatistics errorStatistics_;
    InitialValidator initialValidator_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    AnemometerHeightAssigner anemometerHeightAssigner_;
    BarometerHeightAssigner barometerHeightAssigner_;
    DribuVerticalCoordinateAssigner verticalCoordinateAssigner_;
    BiasCorrector biasCorrector_;
    WindComponentsAssigner windComponentsAssigner_;
    PrescribedObsErrorAssigner prescribedObsErrorAssigner_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_DribuPreprocessor_H
