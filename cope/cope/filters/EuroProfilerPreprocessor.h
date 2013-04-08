/// @file   EuroProfilerPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_EuroProfilerPreprocessor_H
#define cope_filters_EuroProfilerPreprocessor_H

#include "cope/core/Report.h"
#include "cope/core/ReportFilter.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/WindProfilerCodeTypeModifier.h"
#include "cope/filters/EuroProfilerVerticalCoordinateAssigner.h"
#include "cope/filters/WindProfilerWindComponentsAssigner.h"
#include "cope/filters/PrescribedObsErrorAssigner.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses European Wind Profiler observation reports.
/// @ingroup filters

class EuroProfilerPreprocessor : public ReportFilter
{
public:
    EuroProfilerPreprocessor(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    Whitelist whitelist_;
    ErrorStatistics errorStatistics_;
    InitialValidator initialValidator_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    WindProfilerCodeTypeModifier codeTypeModifier_;
    EuroProfilerVerticalCoordinateAssigner verticalCoordinateAssigner_;
    WindProfilerWindComponentsAssigner windComponentsAssigner_;
    PrescribedObsErrorAssigner prescribedObsErrorAssigner_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_EuroProfilerPreprocessor_H
