/// @file   WindProfilerWindComponentsAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/WindProfilerWindComponentsAssigner.h"

#include <cmath>

#include "Log.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/DatumRdbFlag.h"
#include "cope/columns/Level.h"
#include "cope/columns/VerticalCoordinateType.h"

namespace cope {

namespace {
    ReportFilterMaker<WindProfilerWindComponentsAssigner>
    factory("WindProfilerWindComponentsAssigner");
}

WindProfilerWindComponentsAssigner::WindProfilerWindComponentsAssigner(
        const odb::MetaData& metaData)
    : entry_(metaData),
      speed_(metaData),
      direction_(metaData),
      zonal_(metaData),
      meridional_(metaData)
{}

WindProfilerWindComponentsAssigner::~WindProfilerWindComponentsAssigner()
{}

Report& WindProfilerWindComponentsAssigner::operator()(Report& report)
{
    unsigned int status = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        
        switch (entry_.varNo())
        {
        case VarNo::WIND_SPEED_IN_UPPER_AIR:
            speed_ = entry_;
            status |= FOUND_SPEED;
            break;

        case VarNo::WIND_DIRECTION_IN_UPPER_AIR:
            direction_ = entry_;
            status |= FOUND_DIRECTION;
            break;

        case VarNo::WIND_U_COMPONENT_IN_UPPER_AIR:
        case VarNo::WIND_U_COMPONENT_AT_10M:
            zonal_ = entry_;
            status |= FOUND_ZONAL;
            break;

        case VarNo::WIND_V_COMPONENT_IN_UPPER_AIR:
        case VarNo::WIND_V_COMPONENT_AT_10M:
            meridional_ = entry_;
            status |= FOUND_MERIDIONAL;
            break;
        }

        if ((status & FOUND_ALL) == FOUND_ALL)
        {
            checkConsistency(speed_, direction_);
            assignValues(speed_, direction_, zonal_, meridional_);
            assignFlags(speed_, direction_, zonal_, meridional_);
            status = 0;
        }
    }

    return report;
}

void WindProfilerWindComponentsAssigner::checkConsistency(const Entry& speed,
        const Entry& direction)
{
    if (speed.verticalCoordinateType() != direction.verticalCoordinateType())
    {
        Log::error()
            << "WindProfilerWindComponentsAssigner: "
            << "Wind speed and wind direction vertical coordinate types are not consistent."
            << endl;
    }

    if (speed.verticalCoordinate() != direction.verticalCoordinate())
    {
        Log::error()
            << "WindProfilerWindComponentsAssigner: "
            << "Wind speed and wind direction vertical coordinate is not consistent."
            << endl;
    }

    if ((speed.level() & Level::SURFACE) !=
        (direction.level() & Level::SURFACE))
    {
        Log::error()
            << "WindProfilerWindComponentsAssigner: "
            << "Wind speed and wind direction level flag is not consistent."
            << endl;
    }

    if (speed.datumQcFlag() != direction.datumQcFlag())
    {
        Log::error()
            << "WindProfilerWindComponentsAssigner: "
            << "Wind speed and wind direction quality flag is not consistent."
            << endl;
    }
}

void WindProfilerWindComponentsAssigner::assignValues(const Entry& speed,
    const Entry& direction, Entry& zonal, Entry& meridional)
{
    if ((speed.level() & Level::SURFACE) == Level::SURFACE)
    {
        zonal.varNo() = VarNo::WIND_U_COMPONENT_AT_10M;
        meridional.varNo() = VarNo::WIND_V_COMPONENT_AT_10M;
    } else {
        zonal.varNo() = VarNo::WIND_U_COMPONENT_IN_UPPER_AIR;
        meridional.varNo() = VarNo::WIND_V_COMPONENT_IN_UPPER_AIR;
    }

    zonal.level() = speed.level();
    meridional.level() = speed.level();

    if (zonal.level() == 0)
    {
        zonal.level() |= Level::SIGNIFICANT_WIND;
    }

    if (meridional.level() == 0)
    {
        meridional.level() |= Level::SIGNIFICANT_WIND;
    }

    if (zonal.verticalCoordinate() == odb::MISSING_VALUE_REAL ||
        zonal.level() == odb::MISSING_VALUE_INT ||
        zonal.verticalCoordinateType() == odb::MISSING_VALUE_INT ||
        zonal.verticalCoordinateType() != VerticalCoordinateType::GEOPOTENTIAL_HEIGHT)
    {
        zonal.datumStatus() |= DatumStatus::REJECTED;
    }

    if (meridional.verticalCoordinate() == odb::MISSING_VALUE_REAL ||
        meridional.level() == odb::MISSING_VALUE_INT ||
        meridional.verticalCoordinateType() == odb::MISSING_VALUE_INT ||
        meridional.verticalCoordinateType() != VerticalCoordinateType::GEOPOTENTIAL_HEIGHT)
    {
        meridional.datumStatus() |= DatumStatus::REJECTED;
    }

    if (speed.obsValue() != odb::MISSING_VALUE_REAL &&
        direction.obsValue() != odb::MISSING_VALUE_REAL &&
        speed.datumQcFlag() == 0.0)
    {
        zonal.obsValue() = computeZonal(speed.obsValue(),
                           direction.obsValue());
        meridional.obsValue() = computeMeridional(speed.obsValue(),
                                direction.obsValue());
    }
}

void WindProfilerWindComponentsAssigner::assignFlags(Entry& speed, Entry& direction,
    Entry& zonal, Entry& meridional)
{
    zonal.datumRdbFlag().reset();
    meridional.datumRdbFlag().reset();

    int speedPressureFlag = speed.datumRdbFlag() & DatumRdbFlag::VERTICAL_COORDINATE_MASK;
    int directionPressureFlag = direction.datumRdbFlag() & DatumRdbFlag::VERTICAL_COORDINATE_MASK;

    zonal.datumRdbFlag() |= speedPressureFlag;
    meridional.datumRdbFlag() |= speedPressureFlag;

    if (speedPressureFlag != directionPressureFlag)
    {
        zonal.datumStatus() |= DatumStatus::REJECTED;
        meridional.datumStatus() |= DatumStatus::REJECTED;
    }

    if (zonal.obsValue() == odb::MISSING_VALUE_REAL &&
            meridional.obsValue() == odb::MISSING_VALUE_REAL)
    {
        zonal.datumStatus() |= DatumStatus::REJECTED;
        meridional.datumStatus() |= DatumStatus::REJECTED;
    }
    else
    {
        int variableFlag = max(
            speed.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK,
            direction.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK);

        zonal.datumRdbFlag() |= variableFlag;
        meridional.datumRdbFlag() |= variableFlag;
    }
}

} // namespace cope
