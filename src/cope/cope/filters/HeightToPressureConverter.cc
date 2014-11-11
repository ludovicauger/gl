/// @file   HeightToPressureConverter.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/HeightToPressureConverter.h"

#include "Log.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/columns/DatumStatus.h"
#include "cope/meteo/IcaoStandardAtmosphere.h"

namespace cope {

namespace {
    ReportFilterMaker<HeightToPressureConverter>
    factory("HeightToPressureConverter");
}

HeightToPressureConverter::HeightToPressureConverter(const odb::MetaData& metaData)
  : entry_(metaData)
{}

void HeightToPressureConverter::operator()(double* data)
{
    entry_.wrap(data);
    convertHeightToPressure(entry_);
}

Report& HeightToPressureConverter::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it) operator()(*it);

    return report;
}

void HeightToPressureConverter::convertHeightToPressure(Entry& entry)
{
    if (entry.verticalCoordinate() == odb::MISSING_VALUE_REAL)
    {
        entry.datumStatus() |= DatumStatus::REJECTED;
        return;
    }

    switch (entry.verticalCoordinateType())
    {
        case VerticalCoordinateType::GEOPOTENTIAL_HEIGHT:
        {
            const double& height = entry.verticalCoordinate();
            const double pressure = IcaoStandardAtmosphere::pressureAtHeight(height);
            entry.verticalCoordinate() = pressure;
            entry.verticalCoordinateType() = VerticalCoordinateType::PRESSURE;
        }   break;

        case VerticalCoordinateType::PRESSURE:
            break;

        default:
            entry.datumStatus() |= DatumStatus::REJECTED;
            Log::warning()
                << "HeightToPressureConverter: Unknown vertical coordinate type: "
                << entry.verticalCoordinateType() << endl;
    }
}

} // namespace cope
