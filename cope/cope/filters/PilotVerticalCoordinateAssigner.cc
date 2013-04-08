/// @file   PilotVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/PilotVerticalCoordinateAssigner.h"

#include "cope/meteo/constants.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/columns/ReportEvent1.h"
#include "cope/meteo/IcaoStandardAtmosphere.h"

namespace cope {

namespace {
    ReportFilterMaker<PilotVerticalCoordinateAssigner>
    factory("PilotVerticalCoordinateAssigner");
}

PilotVerticalCoordinateAssigner::PilotVerticalCoordinateAssigner(
        const odb::MetaData& metaData)
  : entry_(metaData),
    geopotential_(metaData)
      
{}

PilotVerticalCoordinateAssigner::~PilotVerticalCoordinateAssigner()
{}

Report& PilotVerticalCoordinateAssigner::operator()(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        if (entry_.stationAltitude() == odb::MISSING_VALUE_REAL)
        {
            entry_.reportEvent1() |= ReportEvent1::MISSING_STATION_ALTITUDE;
        }

        switch (entry_.varNo())
        {
        case VarNo::GEOPOTENTIAL:
            if (entry_.verticalCoordinate() == odb::MISSING_VALUE_REAL)
            {
                if (entry_.obsValue() != odb::MISSING_VALUE_REAL)
                {
                    entry_.verticalCoordinate() =
                        IcaoStandardAtmosphere::pressureAtHeight(
                        entry_.obsValue() / GRAVITY);
                    entry_.verticalCoordinateType() =
                        VerticalCoordinateType::PRESSURE;
                }
                entry_.datumStatus() |= DatumStatus::REJECTED;
            }
            geopotential_ = entry_;
            break;

        default:
            if (entry_.verticalCoordinate() == odb::MISSING_VALUE_REAL)
            {
                if (geopotential_.obsValue() != odb::MISSING_VALUE_REAL)
                {
                    entry_.verticalCoordinate() = geopotential_.obsValue();
                    entry_.verticalCoordinateType() =
                        VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;
                } else {
                    entry_.datumStatus() |= DatumStatus::REJECTED;
                }
            }
        }
    }

    return report;
}

} // namespace cope
