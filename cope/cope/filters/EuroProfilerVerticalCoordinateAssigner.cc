/// @file   EuroProfilerVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/EuroProfilerVerticalCoordinateAssigner.h"

#include "cope/meteo/constants.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ReportStatus.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/VerticalCoordinateType.h"

using namespace std;

namespace cope {

namespace {
    ReportFilterMaker<EuroProfilerVerticalCoordinateAssigner>
    factory("EuroProfilerVerticalCoordinateAssigner");
}

EuroProfilerVerticalCoordinateAssigner::EuroProfilerVerticalCoordinateAssigner(const odb::MetaData& metaData)
  : entry_(metaData)
{}

void EuroProfilerVerticalCoordinateAssigner::loadSettings(const Settings& settings)
{}

Report& EuroProfilerVerticalCoordinateAssigner::operator()(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        if (entry_.stationAltitude() == odb::MISSING_VALUE_REAL)
        {
            entry_.reportStatus() |= ReportStatus::REJECTED;
        }

        if (entry_.verticalCoordinate() == odb::MISSING_VALUE_REAL ||
            entry_.verticalCoordinateType() != VerticalCoordinateType::GEOPOTENTIAL_HEIGHT ||
            entry_.stationAltitude() == odb::MISSING_VALUE_REAL)
        {
            entry_.datumStatus() |= DatumStatus::REJECTED;
        }
        else
        {
            entry_.verticalCoordinate() += entry_.stationAltitude();
            entry_.verticalCoordinate() *= GRAVITY;
        }
    }

    return report;
}

} // namespace cope
