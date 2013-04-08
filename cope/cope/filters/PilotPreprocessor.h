/// @file   PilotPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_PilotPreprocessor_H
#define cope_filters_PilotPreprocessor_H

#include "cope/core/Report.h"
#include "cope/core/ReportFilter.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/AnemometerHeightAssigner.h"
#include "cope/filters/BarometerHeightAssigner.h"
#include "cope/filters/PilotVerticalCoordinateAssigner.h"
#include "cope/filters/MultiLevelWindComponentsAssigner.h"
#include "cope/filters/PrescribedObsErrorAssigner.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses PILOT observation reports.
/// @ingroup filters

class PilotPreprocessor : public ReportFilter
{
public:
    PilotPreprocessor(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    Whitelist whitelist_;
    ErrorStatistics errorStatistics_;
    InitialValidator initialValidator_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    AnemometerHeightAssigner anemometerHeightAssigner_;
    BarometerHeightAssigner barometerHeightAssigner_;
    PilotVerticalCoordinateAssigner verticalCoordinateAssigner_;
    MultiLevelWindComponentsAssigner windComponentsAssigner_;
    PrescribedObsErrorAssigner prescribedObsErrorAssigner_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_PilotPreprocessor_H
