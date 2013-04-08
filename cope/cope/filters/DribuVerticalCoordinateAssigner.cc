/// @file   DribuVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/DribuVerticalCoordinateAssigner.h"

#include "cope/columns/VarNo.h"
#include "cope/columns/PressureCode.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/DatumRdbFlag.h"
#include "cope/columns/DatumEvent1.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/core/ReportFilterFactory.h"

using namespace std;

namespace cope {

namespace { ReportFilterMaker<DribuVerticalCoordinateAssigner> factory("DribuVerticalCoordinateAssigner"); }

DribuVerticalCoordinateAssigner::DribuVerticalCoordinateAssigner(const odb::MetaData& metaData)
  : entry_(metaData),
    status_(0),
    mslPressure_(metaData),
    stationPressure_(metaData),
    surfacePressure_(metaData)
{}

DribuVerticalCoordinateAssigner::~DribuVerticalCoordinateAssigner()
{}

Report& DribuVerticalCoordinateAssigner::operator()(Report& report)
{
    firstPass(report);
    secondPass(report);
    return report;
}

void DribuVerticalCoordinateAssigner::firstPass(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        scanEntries(entry_);
    }

    selectSurfacePressureEntry();
}

void DribuVerticalCoordinateAssigner::scanEntries(Entry& entry)
{
    if (entry.varNo() == VarNo::SURFACE_PRESSURE)
    {
        switch (entry.pressureCode())
        {
            case PressureCode::SEA_LEVEL_PRESSURE:
                mslPressure_ = entry;
                status_ |= FOUND_MSL_PRESSURE;
                break;

            case PressureCode::STATION_LEVEL_PRESSURE:
                stationPressure_ = entry;
                status_ |= FOUND_STATION_PRESSURE;
                break;
        }
    }
}

void DribuVerticalCoordinateAssigner::selectSurfacePressureEntry()
{
    if ((status_ & FOUND_MSL_PRESSURE) == FOUND_MSL_PRESSURE)
    {
        surfacePressure_ = mslPressure_;
    }
    else if ((status_ & FOUND_STATION_PRESSURE) == FOUND_STATION_PRESSURE)
    {
        surfacePressure_ = stationPressure_;
    }
}

void DribuVerticalCoordinateAssigner::secondPass(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        assignVerticalCoordinate(entry_);
    }
}

void DribuVerticalCoordinateAssigner::assignVerticalCoordinate(Entry& entry)
{
    switch (entry.varNo())
    {
        case VarNo::SURFACE_PRESSURE:
        {
            ASSERT(status_ & (FOUND_MSL_PRESSURE | FOUND_STATION_PRESSURE));

            entry.verticalCoordinate() = 0.0;
            entry.verticalCoordinateType() = VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;

            if (stationPressure_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry.obsValue() = stationPressure_.obsValue();
            }

            if (entry.pressureCode() == PressureCode::STATION_LEVEL_PRESSURE &&
                entry.obsValue() != odb::MISSING_VALUE_REAL &&
                mslPressure_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry.datumStatus() |= DatumStatus::REJECTED;
                entry.datumEvent1() |= DatumEvent1::NOT_AN_ANALYSIS_VARIABLE;
            }

            entry.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
            entry.datumRdbFlag() |= (entry.datumRdbFlag() >> 15);
        } break;

        case VarNo::GEOPOTENTIAL:
        {
            entry.obsValue() = 0.0;
            entry.verticalCoordinate() = surfacePressure_.obsValue();
            entry.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;

            if (surfacePressure_.obsValue() == odb::MISSING_VALUE_REAL)
                entry.datumStatus() |= DatumStatus::REJECTED;
        } break;

        case VarNo::TEMPERATURE_AT_2M:
        case VarNo::WIND_SPEED_IN_UPPER_AIR:
        case VarNo::WIND_DIRECTION_IN_UPPER_AIR:
        case VarNo::WIND_U_COMPONENT_AT_10M:
        case VarNo::WIND_V_COMPONENT_AT_10M:
        {
            if (entry.verticalCoordinate() == 0.0 &&
                entry.verticalCoordinateType() == VerticalCoordinateType::GEOPOTENTIAL_HEIGHT)
            {
                if (surfacePressure_.obsValue() != odb::MISSING_VALUE_REAL)
                {
                    entry.verticalCoordinate() = surfacePressure_.obsValue();
                    entry.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;

                    entry.datumRdbFlag() |= surfacePressure_.datumRdbFlag() >> 15;
                }
            }
        } break;
    }
}

} // namespace cope
