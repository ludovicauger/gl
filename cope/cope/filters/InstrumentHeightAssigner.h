/// @file   InstrumentHeightAssigner.h
/// @author Tomas Kral, ECMWF, August 2011

#ifndef cope_filters_InstrumentHeightAssigner_H
#define cope_filters_InstrumentHeightAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

class Report; 
class Settings;

/// Assigns height of anemometer and barometer instruments.
/// @note Presently used only for SHIP reports.
/// @ingroup filters

class InstrumentHeightAssigner : public ReportFilter
{
    typedef EntryMaker<AnemometerHeightAccessor,
            BarometerHeightAccessor, StationIdAccessor,
            StationTypeAccessor> Entry;
public:
    InstrumentHeightAssigner(const odb::MetaData& metaData);
    ~InstrumentHeightAssigner();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    static const double SHIP_ANEMOMETER_HEIGHT;
    static const double SHIP_BAROMETER_HEIGHT;
    static const double DRIBU_ANEMOMETER_HEIGHT;
    static const double DRIBU_BAROMETER_HEIGHT;

    void determineInstrumentHeights(const Entry& entry);
    static bool isFiveDigitNumber(const char* value);

    Entry entry_;
    double anemometerHeight_;
    double barometerHeight_;
};


} // namespace cope

#endif // cope_filters_InstrumentHeightAssigner_H

