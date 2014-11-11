/// @file   BarometerHeightAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/BarometerHeightAssigner.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/CodeType.h"

namespace cope {

namespace {
    ReportFilterMaker<BarometerHeightAssigner> factory("BarometerHeightAssigner");
}

const double BarometerHeightAssigner::DRIBU_BAROMETER_HEIGHT = 0.0;
const double BarometerHeightAssigner::SHIP_BAROMETER_HEIGHT = 0.0;

BarometerHeightAssigner::BarometerHeightAssigner(const odb::MetaData& metaData)
  : entry_(metaData)
{}

BarometerHeightAssigner::~BarometerHeightAssigner()
{}

Report& BarometerHeightAssigner::operator()(Report& report)
{
    entry_.wrap(*report.begin());

    const double barometerHeight = determineBarometerHeight(entry_);

    if (barometerHeight == entry_.barometerHeight())
        return report;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        entry_.barometerHeight() = barometerHeight;
    }

    return report;
}

double BarometerHeightAssigner::determineBarometerHeight(const Entry& entry)
{
    switch (entry.obsType())
    {
        case ObsType::DRIBU:
        {
            return DRIBU_BAROMETER_HEIGHT;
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
                    return SHIP_BAROMETER_HEIGHT;
                }
                default:
                    return entry.barometerHeight();
            }
        }
        case ObsType::PILOT:
        {
            if (entry.codeType() == CodeType::SHIP_PILOT)
                return SHIP_BAROMETER_HEIGHT;
            else
                return entry.barometerHeight();
        }
        default:
            return entry.barometerHeight();
    }
}

} // namespace cope
