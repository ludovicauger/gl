/// @file   ShipVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/ShipVerticalCoordinateAssigner.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/PressureCode.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/DatumRdbFlag.h"
#include "cope/columns/DatumEvent1.h"
#include "cope/columns/VerticalCoordinateType.h"

namespace cope {

namespace {
    ReportFilterMaker<ShipVerticalCoordinateAssigner>
    factory("ShipVerticalCoordinateAssigner");
}

ShipVerticalCoordinateAssigner::ShipVerticalCoordinateAssigner(const odb::MetaData& metaData)
  : status_(0),
    entry_(metaData),
    seaLevelPressure_(metaData),
    stationPressure_(metaData)
{}

ShipVerticalCoordinateAssigner::~ShipVerticalCoordinateAssigner()
{}

Report& ShipVerticalCoordinateAssigner::operator()(Report& report)
{
    firstPass(report);
    secondPass(report);
    return report;
}

void ShipVerticalCoordinateAssigner::firstPass(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        scanEntries(entry_);
    }
}

void ShipVerticalCoordinateAssigner::scanEntries(Entry& entry)
{
    if (entry.varNo() == VarNo::SURFACE_PRESSURE)
    {
        switch (entry.pressureCode())
        {
        case PressureCode::SEA_LEVEL_PRESSURE:
            seaLevelPressure_ = entry;
            status_ |= FOUND_MSL_PRESSURE;
            break;

        case PressureCode::STATION_LEVEL_PRESSURE:
            stationPressure_ = entry;
            status_ |= FOUND_STATION_PRESSURE;
            break;
        }
    }
}

void ShipVerticalCoordinateAssigner::secondPass(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        assignVerticalCoordinate(entry_);
    }
}

void ShipVerticalCoordinateAssigner::assignVerticalCoordinate(Entry& entry)
{
    switch (entry.varNo())
    {
        case VarNo::SURFACE_PRESSURE:
        {
            entry.verticalCoordinate() = 0.0;
            entry.verticalCoordinateType() = VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;

            if (entry.pressureCode() == PressureCode::STATION_LEVEL_PRESSURE)
            {
                entry.obsValue() = odb::MISSING_VALUE_REAL;

                if (seaLevelPressure_.obsValue() != odb::MISSING_VALUE_REAL)
                    entry.datumStatus() |= DatumStatus::REJECTED;
            }

            entry.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
            entry.datumRdbFlag() |= entry.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
        }
        break;
        case VarNo::GEOPOTENTIAL:
        {
            entry.obsValue() = 0.0;
            entry.verticalCoordinate() = seaLevelPressure_.obsValue();
            entry.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;

            if (seaLevelPressure_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry.datumRdbFlag() |= seaLevelPressure_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
        }
        break;
        case VarNo::TEMPERATURE_AT_2M:
        case VarNo::DEW_POINT_AT_2M:
        case VarNo::WIND_SPEED_IN_UPPER_AIR:
        case VarNo::WIND_DIRECTION_IN_UPPER_AIR:
        case VarNo::WIND_U_COMPONENT_AT_10M:
        case VarNo::WIND_V_COMPONENT_AT_10M:
        case VarNo::RELATIVE_HUMIDITY_AT_2M:
        case VarNo::PRESSURE_TENDENCY:
        case VarNo::SHIP_SPEED:
        case VarNo::SHIP_DIRECTION:
        {
            if (seaLevelPressure_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry.verticalCoordinate() = seaLevelPressure_.obsValue();
                entry.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                entry.datumRdbFlag() |= seaLevelPressure_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
        }
        break;
    }
}

} // namespace cope
