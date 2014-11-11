/// @file   MetarVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/MetarVerticalCoordinateAssigner.h"

#include "Log.h"

#include "cope/meteo/constants.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/PressureCode.h"
#include "cope/columns/ReportStatus.h"
#include "cope/columns/ReportRdbFlag.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/DatumRdbFlag.h"
#include "cope/columns/VerticalCoordinateType.h"

namespace cope {

namespace { ReportFilterMaker<MetarVerticalCoordinateAssigner> factory("MetarVerticalCoordinateAssigner"); }

MetarVerticalCoordinateAssigner::MetarVerticalCoordinateAssigner(
        const odb::MetaData& metaData)
  : status_(0),
    entry_(metaData),
    stationPressure_(metaData)
{}

MetarVerticalCoordinateAssigner::~MetarVerticalCoordinateAssigner()
{}

Report& MetarVerticalCoordinateAssigner::operator()(Report& report)
{
    scanEntries(report);

    if (canAssignVerticalCoordinate())
        assignVerticalCoordinate(report);
    else
        rejectAllEntries(report);

    return report;
}

void MetarVerticalCoordinateAssigner::scanEntries(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        if (entry_.varNo() == VarNo::SURFACE_PRESSURE &&
            entry_.pressureCode() == PressureCode::STATION_LEVEL_PRESSURE)
        {
            if ((status_ & FOUND_STATION_PRESSURE) == FOUND_STATION_PRESSURE)
            {
                throw Abort("MetarVerticalCoordinateAssigner: "
                      "Station pressure found more than once.");
            }

            stationPressure_ = entry_;
            status_ |= FOUND_STATION_PRESSURE;
        }
    }
}

bool MetarVerticalCoordinateAssigner::canAssignVerticalCoordinate() const
{
    return ((status_ & FOUND_STATION_PRESSURE) == FOUND_STATION_PRESSURE && 
        (stationPressure_.obsValue() != odb::MISSING_VALUE_REAL)) ||
        (stationPressure_.stationAltitude() != odb::MISSING_VALUE_REAL);
}

void MetarVerticalCoordinateAssigner::assignVerticalCoordinate(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        switch (entry_.varNo())
        {
        case VarNo::SURFACE_PRESSURE:

            entry_.verticalCoordinate() = (entry_.stationAltitude() != odb::MISSING_VALUE_REAL)
                ? entry_.stationAltitude() * GRAVITY : odb::MISSING_VALUE_REAL;
            entry_.verticalCoordinateType() = VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;

            entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
            entry_.datumRdbFlag() |= max(
                    entry_.reportRdbFlag() >> ReportRdbFlag::ALTITUDE_OFFSET,
                    entry_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET);
            break;

        default:
            if (stationPressure_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = stationPressure_.obsValue();
                entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;
                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= stationPressure_.datumRdbFlag()
                    >> DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (entry_.stationAltitude() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = entry_.stationAltitude() * GRAVITY;
                entry_.verticalCoordinateType() = VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;
                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= entry_.reportRdbFlag() >> ReportRdbFlag::ALTITUDE_OFFSET;
            }
        }
    }
}

void MetarVerticalCoordinateAssigner::rejectAllEntries(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        entry_.datumStatus() |= DatumStatus::REJECTED;
        entry_.reportStatus() |= ReportStatus::REJECTED;
        entry_.obsValue() = odb::MISSING_VALUE_REAL; // NOTE: Current feedback needs this.
    }
}

} // namespace cope
