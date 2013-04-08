/// @file   AmericanWindProfilerPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_AmericanWindProfilerPreprocessor_H
#define cope_filters_AmericanWindProfilerPreprocessor_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/AmericanProfilerVerticalCoordinateAssigner.h"
#include "cope/filters/PrescribedObsErrorAssigner.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses American Wind Profiler observation reports.
/// @ingroup filters

class AmericanWindProfilerPreprocessor : public ReportFilter
{
public:
    AmericanWindProfilerPreprocessor(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    Whitelist whitelist_;
    InitialValidator initialValidator_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    AmericanProfilerVerticalCoordinateAssigner verticalCoordinateAssigner_;
    PrescribedObsErrorAssigner prescribedObsErrorAssigner_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_AmericanWindProfilerPreprocessor_H
