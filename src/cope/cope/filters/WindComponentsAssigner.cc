/// @file   WindComponentsAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/WindComponentsAssigner.h"

#include <cmath>

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/meteo/constants.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/DatumRdbFlag.h"

namespace cope {

namespace {
ReportFilterMaker<WindComponentsAssigner> factory("WindComponentsAssigner");
}

WindComponentsAssigner::WindComponentsAssigner(const odb::MetaData& metaData)
  : status_(0),
    entry_(metaData),
    speed_(metaData),
    direction_(metaData),
    zonal_(metaData),
    meridional_(metaData)
{}

Report& WindComponentsAssigner::operator()(Report& report)
{
    status_ = 0;

    bool allEntriesFound = findEntries(report);

    if (allEntriesFound)
    {
        assignValues();
        assignFlags();
    }

    return report;
}

bool WindComponentsAssigner::findEntries(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        
        if ((status_ & FOUND_ALL) == FOUND_ALL)
            return true;

        switch (entry_.varNo())
        {
            case VarNo::WIND_SPEED_IN_UPPER_AIR:
                speed_ = entry_;
                status_ |= FOUND_SPEED;
                break;

            case VarNo::WIND_DIRECTION_IN_UPPER_AIR:
                direction_ = entry_;
                status_ |= FOUND_DIRECTION;
                break;

            case VarNo::WIND_U_COMPONENT_IN_UPPER_AIR:
            case VarNo::WIND_U_COMPONENT_AT_10M:
                zonal_ = entry_;
                status_ |= FOUND_ZONAL;
                break;

            case VarNo::WIND_V_COMPONENT_IN_UPPER_AIR:
            case VarNo::WIND_V_COMPONENT_AT_10M:
                meridional_ = entry_;
                status_ |= FOUND_MERIDIONAL;
                break;
        }
    }
    if ((status_ & FOUND_ALL) == FOUND_ALL)
        return true;
    else
        return false;
}

void WindComponentsAssigner::assignValues()
{
    zonal_.obsValue() = computeZonal(speed_.obsValue(),
            direction_.obsValue());
    meridional_.obsValue() = computeMeridional(speed_.obsValue(),
            direction_.obsValue());
}

void WindComponentsAssigner::assignFlags()
{
    zonal_.datumRdbFlag().reset();
    meridional_.datumRdbFlag().reset();

    int speedPressureFlag = (speed_.datumRdbFlag() &
            DatumRdbFlag::VERTICAL_COORDINATE_MASK);
    int directionPressureFlag = (direction_.datumRdbFlag() &
            DatumRdbFlag::VERTICAL_COORDINATE_MASK);

    zonal_.datumRdbFlag() |= speedPressureFlag;
    meridional_.datumRdbFlag() |= speedPressureFlag;

    if (speedPressureFlag != directionPressureFlag)
    {
        zonal_.datumStatus() |= DatumStatus::REJECTED;
        meridional_.datumStatus() |= DatumStatus::REJECTED;
    }

    if (zonal_.obsValue() == odb::MISSING_VALUE_REAL &&
            meridional_.obsValue() == odb::MISSING_VALUE_REAL)
    {
        zonal_.datumStatus() |= DatumStatus::REJECTED;
        meridional_.datumStatus() |= DatumStatus::REJECTED;
    }
    else
    {
        int variableFlag = max(
            speed_.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK,
            direction_.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK);

        zonal_.datumRdbFlag() |= variableFlag;
        meridional_.datumRdbFlag() |= variableFlag;
    }
}

double WindComponentsAssigner::computeZonal(double speed, double direction)
{
    bool speedIsNotMissing = (speed != odb::MISSING_VALUE_REAL);
    bool directionIsNotMissing = (direction != odb::MISSING_VALUE_REAL);

    return (speedIsNotMissing && directionIsNotMissing)
        ? - speed * sin(direction * DEGREES_TO_RADIANS)
        : odb::MISSING_VALUE_REAL;
}

double WindComponentsAssigner::computeMeridional(double speed, double direction)
{
    bool speedIsNotMissing = (speed != odb::MISSING_VALUE_REAL);
    bool directionIsNotMissing = (direction != odb::MISSING_VALUE_REAL);

    return (speedIsNotMissing && directionIsNotMissing)
        ? - speed * cos(direction * DEGREES_TO_RADIANS)
        : odb::MISSING_VALUE_REAL;
}

} // namespace cope
