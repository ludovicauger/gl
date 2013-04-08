/// @file   LandSynopVerticalCoordinateAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/LandSynopVerticalCoordinateAssigner.h"

#include <cmath>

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
#include "cope/columns/DatumEvent1.h"
#include "cope/columns/VerticalCoordinateType.h"

using namespace std;

namespace cope {

namespace { ReportFilterMaker<LandSynopVerticalCoordinateAssigner> factory("LandSynopVerticalCoordinateAssigner"); }

LandSynopVerticalCoordinateAssigner::LandSynopVerticalCoordinateAssigner(const odb::MetaData& metaData)
  : status_(0),
    entry_(metaData),
    msl_(metaData),
    station_(metaData),
    reported_(metaData),
    surfacePressure_(metaData),
    geopotential_(metaData)
{}

LandSynopVerticalCoordinateAssigner::~LandSynopVerticalCoordinateAssigner()
{}

Report& LandSynopVerticalCoordinateAssigner::operator()(Report& report)
{
    firstPass(report);

    if (hasFound(FOUND_MSL_PRESSURE) && // low-synop
            station_.obsValue() == odb::MISSING_VALUE_REAL &&
            msl_.obsValue() == odb::MISSING_VALUE_REAL &&
            geopotential_.obsValue() == odb::MISSING_VALUE_REAL &&
            geopotential_.stationAltitude() == odb::MISSING_VALUE_REAL)
    {
        rejectAllEntries(report);
        return report;
    }

    assignVerticalCoordinate(report);
    assignDatumStatusAndDatumEvent1();

    return report;
}

void LandSynopVerticalCoordinateAssigner::firstPass(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        scanEntries(entry_);
    }

    chooseSurfacePressure();
}

void LandSynopVerticalCoordinateAssigner::scanEntries(Entry& entry)
{
    if (entry.varNo() == VarNo::SURFACE_PRESSURE)
    {
        switch (entry.pressureCode())
        {
            case PressureCode::SEA_LEVEL_PRESSURE:
            {
                msl(entry);
                updateStatus(FOUND_MSL_PRESSURE);
            }   break;

            case PressureCode::STATION_LEVEL_PRESSURE:
            {
                station(entry);
                updateStatus(FOUND_STATION_PRESSURE);
            }   break;

            case odb::MISSING_VALUE_INT:
            // NOTE: The following codes seem to never occur.
            case PressureCode::PRESSURE_AT_500GPM:
            case PressureCode::PRESSURE_AT_1000GPM:
            case PressureCode::PRESSURE_AT_2000GPM:
            case PressureCode::PRESSURE_AT_3000GPM:
            case PressureCode::PRESSURE_AT_4000GPM:
            {
                reported_ = entry;
                updateStatus(FOUND_REPORTED_PRESSURE);
            }   break;

            default:
                Log::error()
                    << "LandSynopVerticalCoordinateAssigner: Unexpected pressure code: "
                    << entry.pressureCode() << endl;
        }
    }
    else if (entry.varNo() == VarNo::GEOPOTENTIAL)
    {
        geopotential_ = entry;
        updateStatus(FOUND_GEOPOTENTIAL);
    }
}

void LandSynopVerticalCoordinateAssigner::chooseSurfacePressure()
{
    if (hasFound(FOUND_STATION_PRESSURE))
        surfacePressure_ = station_;

    else if (hasFound(FOUND_MSL_PRESSURE))
        surfacePressure_ = msl_;

    else if (hasFound(FOUND_REPORTED_PRESSURE))
        surfacePressure_ = reported_;
}

void LandSynopVerticalCoordinateAssigner::assignVerticalCoordinate(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        switch (entry_.varNo())
        {
        case VarNo::SURFACE_PRESSURE:
        {
            entry_.verticalCoordinateType() = VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;

            switch (entry_.pressureCode())
            {
                case PressureCode::STATION_LEVEL_PRESSURE:
                    entry_.verticalCoordinate() =
                        (entry_.stationAltitude() != odb::MISSING_VALUE_REAL)
                            ? entry_.stationAltitude() * GRAVITY
                            : odb::MISSING_VALUE_REAL;

                    entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                    entry_.datumRdbFlag() |= max(
                            entry_.reportRdbFlag()
                                >> ReportRdbFlag::ALTITUDE_OFFSET,
                            entry_.datumRdbFlag()
                                >> DatumRdbFlag::VARIABLE_OFFSET);
                    break;

                case PressureCode::SEA_LEVEL_PRESSURE:
                    entry_.verticalCoordinate() = 0.0;
                    entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                    break;

                // Nothing to be done for others, keep the vertical
                // coordinate as is!
            };
        } break;

        case VarNo::GEOPOTENTIAL:
        {
            entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;

            if (hasFound(FOUND_STATION_PRESSURE) &&
                    station_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = station_.obsValue();
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;
                entry_.obsValue() =
                    (entry_.stationAltitude() != odb::MISSING_VALUE_REAL)
                        ? entry_.stationAltitude() * GRAVITY
                        : odb::MISSING_VALUE_REAL;

                entry_.datumRdbFlag().reset();
                entry_.datumRdbFlag() |= max(
                        entry_.reportRdbFlag()
                            >> ReportRdbFlag::ALTITUDE_OFFSET
                            << DatumRdbFlag::VARIABLE_OFFSET,
                        station_.datumRdbFlag()
                            & DatumRdbFlag::VARIABLE_MASK);
                entry_.datumRdbFlag() |= station_.datumRdbFlag() >>
                        DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (hasFound(FOUND_MSL_PRESSURE) && 
                    msl_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = msl_.obsValue();
                entry_.pressureCode() = PressureCode::SEA_LEVEL_PRESSURE;
                entry_.obsValue() = 0.0;

                entry_.datumRdbFlag() = 0;
                entry_.datumRdbFlag() |= msl_.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= msl_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (hasFound(FOUND_REPORTED_PRESSURE))
            {
                entry_.verticalCoordinate() = reported_.obsValue();
                entry_.obsValue() = reported_.verticalCoordinate();
                // TODO: flags
            }
            else
            {
                entry_.verticalCoordinate() = odb::MISSING_VALUE_REAL;
                entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;
                entry_.obsValue() =
                    (entry_.stationAltitude() != odb::MISSING_VALUE_REAL)
                        ? entry_.stationAltitude() * GRAVITY
                        : odb::MISSING_VALUE_REAL;
                // TODO: flags
            }
        } break;

        case VarNo::TEMPERATURE_AT_2M:
        case VarNo::DEW_POINT_AT_2M:
        case VarNo::WIND_SPEED_IN_UPPER_AIR:
        case VarNo::WIND_DIRECTION_IN_UPPER_AIR:
        case VarNo::WIND_U_COMPONENT_AT_10M:
        case VarNo::WIND_V_COMPONENT_AT_10M:
        case VarNo::RELATIVE_HUMIDITY_AT_2M:
        case VarNo::PRESSURE_TENDENCY:
        case VarNo::SNOW_DEPTH:
        case VarNo::RAIN_DURATION:
        case VarNo::RAINFALL_IN_6H:
        case VarNo::SNOWFALL_IN_6H:
        {
            if (hasFound(FOUND_STATION_PRESSURE) && 
                    station_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = station_.obsValue();
                entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;

                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= station_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (hasFound(FOUND_MSL_PRESSURE) &&
                    msl_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = msl_.obsValue();
                entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                entry_.pressureCode() = PressureCode::SEA_LEVEL_PRESSURE;

                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= msl_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (hasFound(FOUND_REPORTED_PRESSURE) && 
                    reported_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = reported_.obsValue();
                entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                // NOTE: Reported pressure's ppcode seems to be always missing.
                if (reported_.pressureCode() != odb::MISSING_VALUE_INT)
                    entry_.pressureCode() = reported_.pressureCode();
                else
                    entry_.pressureCode() = geopotential_.pressureCode();

                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= reported_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (geopotential_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = geopotential_.obsValue();
                entry_.verticalCoordinateType() =
                        VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;

                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= geopotential_.datumRdbFlag() >> DatumRdbFlag::VARIABLE_OFFSET;
            }
            else if (entry_.stationAltitude() != odb::MISSING_VALUE_REAL)
            {
                entry_.verticalCoordinate() = entry_.stationAltitude() * GRAVITY;
                entry_.verticalCoordinateType() =
                        VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;
                entry_.pressureCode() = reported_.pressureCode();

                entry_.datumRdbFlag() &= DatumRdbFlag::VARIABLE_MASK;
                entry_.datumRdbFlag() |= entry_.reportRdbFlag() >> ReportRdbFlag::ALTITUDE_OFFSET;
            }
            else if (hasFound(FOUND_REPORTED_PRESSURE))
            {
                entry_.verticalCoordinate() = odb::MISSING_VALUE_REAL;
                entry_.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
                entry_.pressureCode() = reported_.pressureCode();
                // TODO: flags
            }
            else
            {
                entry_.verticalCoordinate() = odb::MISSING_VALUE_REAL;
                entry_.verticalCoordinateType() = VerticalCoordinateType::GEOPOTENTIAL_HEIGHT;
                entry_.pressureCode() = PressureCode::STATION_LEVEL_PRESSURE;
                // TODO: flags
            }
        } break;
        }
    }
}

void LandSynopVerticalCoordinateAssigner::assignDatumStatusAndDatumEvent1()
{
    if (hasFound(FOUND_MSL_PRESSURE) && hasFound(FOUND_STATION_PRESSURE))
    {
        if (msl_.obsValue() != odb::MISSING_VALUE_REAL)
        {
            if (station_.obsValue() != odb::MISSING_VALUE_REAL)
            {
                msl_.datumStatus() |= DatumStatus::REJECTED;
                msl_.datumEvent1() |= DatumEvent1::NOT_AN_ANALYSIS_VARIABLE;
            }
        }
        else if (msl_.obsValue() == odb::MISSING_VALUE_REAL &&
                station_.obsValue() != odb::MISSING_VALUE_REAL)
        {
            msl_.datumEvent1() |= DatumEvent1::NOT_AN_ANALYSIS_VARIABLE;
        }
        else if (msl_.obsValue() == odb::MISSING_VALUE_REAL &&
                station_.obsValue() == odb::MISSING_VALUE_REAL)
        {
            msl_.datumEvent1() |= DatumEvent1::NOT_AN_ANALYSIS_VARIABLE;
        }
    }
    else if (hasFound(FOUND_REPORTED_PRESSURE) && hasFound(FOUND_STATION_PRESSURE))
    {
        if (reported_.obsValue() != odb::MISSING_VALUE_REAL)
        {
            reported_.datumStatus() |= DatumStatus::REJECTED;
            reported_.datumEvent1() |= DatumEvent1::NOT_AN_ANALYSIS_VARIABLE;
        }
    }
}

void LandSynopVerticalCoordinateAssigner::rejectAllEntries(Report& report)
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
