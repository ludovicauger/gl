/// @file   InstrumentHeightAssigner.cc
/// @author Tomas Kral, ECMWF, August 2011

#include "cope/filters/InstrumentHeightAssigner.h"

#include "cope/core/Report.h"
#include "cope/columns/StationType.h"

namespace cope {

const double InstrumentHeightAssigner::SHIP_ANEMOMETER_HEIGHT = 25.0;
const double InstrumentHeightAssigner::SHIP_BAROMETER_HEIGHT = 0.0;
const double InstrumentHeightAssigner::DRIBU_ANEMOMETER_HEIGHT = 10.0;
const double InstrumentHeightAssigner::DRIBU_BAROMETER_HEIGHT = 0.0;

InstrumentHeightAssigner::InstrumentHeightAssigner(const odb::MetaData& metaData)
    : entry_(metaData),
      anemometerHeight_(odb::MISSING_VALUE_REAL),
      barometerHeight_(odb::MISSING_VALUE_REAL)
{}

InstrumentHeightAssigner::~InstrumentHeightAssigner()
{}

Report& InstrumentHeightAssigner::operator()(Report& report)
{
    entry_.wrap(*report.begin());

    determineInstrumentHeights(entry_);

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        entry_.anemometerHeight() = anemometerHeight_;
        entry_.barometerHeight() = barometerHeight_;
    }

    return report;
}

void InstrumentHeightAssigner::determineInstrumentHeights(const Entry& entry)
{
    anemometerHeight_ = SHIP_ANEMOMETER_HEIGHT;
    barometerHeight_ = SHIP_BAROMETER_HEIGHT;

    if (entry.stationType() == StationType::AUTOMATIC &&
            isFiveDigitNumber(entry.stationId()))
    {
        anemometerHeight_ = DRIBU_ANEMOMETER_HEIGHT;
        barometerHeight_ = DRIBU_BAROMETER_HEIGHT;
    }

    if (entry.anemometerHeight() != odb::MISSING_VALUE_REAL)
        anemometerHeight_ = entry.anemometerHeight();
}

bool InstrumentHeightAssigner::isFiveDigitNumber(const char* value)
{
    const char* c = value;
    int count = 0;

    while (*c && *c != ' ' && count <= 5)
    {
        if (!isdigit(*c)) return false;
        ++c;
        ++count;
    }

    return count == 5 ? true : false;
}

} // namespace cope
