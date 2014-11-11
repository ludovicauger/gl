/// @file   AnemometerHeightAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/AnemometerHeightAssigner.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/CodeType.h"
#include "cope/columns/StationType.h"

namespace {

bool isFiveDigitNumber(const char* value)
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

} // namespace (anonymous)

namespace cope {

namespace {
    ReportFilterMaker<AnemometerHeightAssigner> factory("AnemometerHeightAssigner");
}

const double AnemometerHeightAssigner::DRIBU_ANEMOMETER_HEIGHT = 10.0;
const double AnemometerHeightAssigner::SHIP_ANEMOMETER_HEIGHT = 25.0;

AnemometerHeightAssigner::AnemometerHeightAssigner(const odb::MetaData& metaData)
  : entry_(metaData)
{}

AnemometerHeightAssigner::~AnemometerHeightAssigner()
{}

Report& AnemometerHeightAssigner::operator()(Report& report)
{
    entry_.wrap(*report.begin());

    const double anemometerHeight = determineAnemometerHeight(entry_);

    if (anemometerHeight == entry_.anemometerHeight())
        return report;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        entry_.anemometerHeight() = anemometerHeight;
    }

    return report;
}

double AnemometerHeightAssigner::determineAnemometerHeight(const Entry& entry)
{
    if (entry.anemometerHeight() != odb::MISSING_VALUE_REAL)
        return entry.anemometerHeight();

    switch (entry.obsType())
    {
        case ObsType::DRIBU:
        {
            return DRIBU_ANEMOMETER_HEIGHT;
        }
        case ObsType::SYNOP:
        {
            switch (entry.codeType())
            {
                case CodeType::SHIP_SYNOP:
                case CodeType::ABBREV_SHIP_SYNOP:
                case CodeType::REDUCED_SHIP_SYNOP:
                case CodeType::AUTOMATIC_SHIP_SYNOP:
                {
                    if (entry.stationType() == StationType::AUTOMATIC &&
                            isFiveDigitNumber(entry.stationId()))
                        return DRIBU_ANEMOMETER_HEIGHT;
                    else
                        return SHIP_ANEMOMETER_HEIGHT;
                }
                default:
                    return entry.anemometerHeight();
            }
        }
        case ObsType::PILOT:
        {
            if (entry.codeType() == CodeType::SHIP_PILOT)
                return SHIP_ANEMOMETER_HEIGHT;
            else
                return entry.anemometerHeight();
        }
        default:
            return entry.anemometerHeight();
    }
}

} // namespace cope
