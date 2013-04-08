/// @file   ConvPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_ConvPreprocessor_H
#define cope_filters_ConvPreprocessor_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Accessors.h"
#include "cope/filters/AirepPreprocessor.h"
#include "cope/filters/DribuPreprocessor.h"
#include "cope/filters/ShipPreprocessor.h"
#include "cope/filters/MetarPreprocessor.h"
#include "cope/filters/LandSynopPreprocessor.h"
#include "cope/filters/PilotPreprocessor.h"
#include "cope/filters/EuroProfilerPreprocessor.h"
#include "cope/filters/AmericanWindProfilerPreprocessor.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Preprocesses conventional observation reports.
/// @ingroup filters

class ConvPreprocessor : public ReportFilter
{
    typedef EntryMaker<ObsTypeAccessor, CodeTypeAccessor> Entry;
public:
    ConvPreprocessor(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    Entry entry_;
    AirepPreprocessor airep_;
    DribuPreprocessor dribu_;
    ShipPreprocessor ship_;
    MetarPreprocessor metar_;
    LandSynopPreprocessor landSynop_;
    PilotPreprocessor pilot_;
    EuroProfilerPreprocessor ewp_;
    AmericanWindProfilerPreprocessor awp_;
};

} // namespace cope

#endif // cope_filters_ConvPreprocessor_H
