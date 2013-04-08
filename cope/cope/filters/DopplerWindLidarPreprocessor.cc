/// @file   DopplerWindLidarPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/DopplerWindLidarPreprocessor.h"

#include "cope/meteo/constants.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/Level.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/ReportRdbFlag.h"
#include "cope/columns/DatumRdbFlag.h"

namespace cope {

namespace { ReportFilterMaker<DopplerWindLidarPreprocessor> factory("dwl"); }

DopplerWindLidarPreprocessor::DopplerWindLidarPreprocessor(const odb::MetaData& metaData)
  : entry_(metaData),
    whitelist_(),
    initialValidator_(metaData),
    instrumentTypeAssigner_(metaData),
    finalObsErrorAssigner_(metaData),
    whitelistFilter_(metaData, whitelist_),
    finalChecker_(metaData)
{}

Report& DopplerWindLidarPreprocessor::operator()(Report& report)
{
    initialValidator_(report);
    instrumentTypeAssigner_(report);
    preprocess(report);
    finalObsErrorAssigner_(report);
    whitelistFilter_(report);
    finalChecker_(report);

    return report;
}

void DopplerWindLidarPreprocessor::preprocess(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        assignVerticalCoordinate(entry_);
        validate(entry_);
    }
}

void DopplerWindLidarPreprocessor::assignVerticalCoordinate(Entry& entry)
{
    if (entry.verticalCoordinateType() ==
            VerticalCoordinateType::GEOPOTENTIAL_HEIGHT)
    {
        if (entry.stationAltitude() == odb::MISSING_VALUE_REAL ||
                entry.verticalCoordinate() == odb::MISSING_VALUE_REAL)
            entry.datumStatus() |= DatumStatus::REJECTED;
        else
        {
            entry.verticalCoordinate() += entry.stationAltitude();
            entry.verticalCoordinate() *= GRAVITY;

            entry.datumRdbFlag() |= max(
                entry.reportRdbFlag()
                    >> ReportRdbFlag::ALTITUDE_OFFSET,
                entry.datumRdbFlag()
                    & DatumRdbFlag::VERTICAL_COORDINATE_MASK);
        }
    }
}

void DopplerWindLidarPreprocessor::validate(Entry& entry)
{
    if (entry.verticalCoordinate() == odb::MISSING_VALUE_REAL ||
        entry.level() == odb::MISSING_VALUE_INT ||
        entry.verticalCoordinateType() == odb::MISSING_VALUE_INT)
    {
        entry.datumStatus() |= DatumStatus::REJECTED;
    }
}

} // namespace cope
