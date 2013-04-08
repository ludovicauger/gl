/// @file   ShipPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_ShipPreprocessor_H
#define cope_filters_ShipPreprocessor_H

#include "cope/core/Report.h"
#include "cope/core/ReportFilter.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/AnemometerHeightAssigner.h"
#include "cope/filters/BarometerHeightAssigner.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/ShipVerticalCoordinateAssigner.h"
#include "cope/filters/BiasCorrector.h"
#include "cope/filters/WindComponentsAssigner.h"
#include "cope/filters/PrescribedObsErrorAssigner.h"
#include "cope/filters/RelativeHumidityAssigner.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses SHIP observation reports.
/// @ingroup filters

class ShipPreprocessor : public ReportFilter
{
public:
    explicit ShipPreprocessor(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    Whitelist whitelist_;
    ErrorStatistics errorStatistics_;
    InitialValidator initialValidator_;
    AnemometerHeightAssigner anemometerHeightAssigner_;
    BarometerHeightAssigner barometerHeightAssigner_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    ShipVerticalCoordinateAssigner verticalCoordinateAssigner_;
    BiasCorrector biasCorrector_;
    WindComponentsAssigner windComponentsAssigner_;
    PrescribedObsErrorAssigner prescribedObsErrorAssigner_;
    RelativeHumidityAssigner relativeHumidityAssigner_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_ShipPreprocessor_H
