/// @file   AmericanProfilerVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/AmericanProfilerVerticalCoordinateAssigner.h"

#include "cope/meteo/constants.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/CodeType.h"
#include "cope/columns/Level.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/DatumRdbFlag.h"
#include "cope/columns/ReportRdbFlag.h"

namespace cope {

AmericanProfilerVerticalCoordinateAssigner::AmericanProfilerVerticalCoordinateAssigner(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& AmericanProfilerVerticalCoordinateAssigner::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);

        if (entry_.codeType() == CodeType::AMERICAN_WIND_PROFILER)
        {
            setLevel(entry_);
            assignVerticalCoordinate(entry_);
            validate(entry_);
        }
    }

    return report;
}

void AmericanProfilerVerticalCoordinateAssigner::setLevel(Entry& entry)
{
    if (entry.level() == 0)
        entry.level() |= Level::SIGNIFICANT_WIND;
}
        
void AmericanProfilerVerticalCoordinateAssigner::assignVerticalCoordinate(Entry& entry)
{
    if (entry.verticalCoordinateType() == VerticalCoordinateType::GEOPOTENTIAL_HEIGHT)
    {
        if (entry.stationAltitude() == odb::MISSING_VALUE_REAL ||
            entry.verticalCoordinate() == odb::MISSING_VALUE_REAL)
        {
            entry.datumStatus() |= DatumStatus::REJECTED;
        }
        else {
            entry.verticalCoordinate() += entry.stationAltitude();
            entry.verticalCoordinate() *= GRAVITY;

            entry.datumRdbFlag() |= max(
                entry.reportRdbFlag() >> ReportRdbFlag::ALTITUDE_OFFSET,
                entry.datumRdbFlag() & DatumRdbFlag::VERTICAL_COORDINATE_MASK);
        }
    }
}

void AmericanProfilerVerticalCoordinateAssigner::validate(Entry& entry)
{
    if (entry.verticalCoordinate() == odb::MISSING_VALUE_REAL ||
        entry.verticalCoordinateType() == odb::MISSING_VALUE_INT ||
        entry.level() == odb::MISSING_VALUE_INT)
    {
        entry.datumStatus() |= DatumStatus::REJECTED;
    }
}

} // namespace cope
