/// @file   PrescribedObsErrorAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/PrescribedObsErrorAssigner.h"

#include "Resource.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/DatumStatus.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/CodeType.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/VerticalCoordinateType.h"

namespace cope {

namespace {
    ReportFilterMaker<PrescribedObsErrorAssigner>
    factory("PrescribedObsErrorAssigner");
}

PrescribedObsErrorAssigner::PrescribedObsErrorAssigner(
    const odb::MetaData& metaData)
  : status_(0),
    entry_(metaData),
    geopotential_(metaData),
    errorStatistics_()
{
    errorStatistics_.loadFromFile(Resource<string>("$COPE_ERROR_STATISTICS", ""));
}

PrescribedObsErrorAssigner::PrescribedObsErrorAssigner(
    const odb::MetaData& metaData, const ErrorStatistics& errorStatistics)
  : status_(0),
    entry_(metaData),
    geopotential_(metaData),
    errorStatistics_(errorStatistics)
{
    errorStatistics_.loadFromFile(Resource<string>("$COPE_ERROR_STATISTICS", ""));
}

PrescribedObsErrorAssigner::~PrescribedObsErrorAssigner()
{}

Report& PrescribedObsErrorAssigner::operator()(Report& report)
{
    firstPass(report);
    secondPass(report);

    return report;
}

void PrescribedObsErrorAssigner::firstPass(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        entry_.prescribedError() = errorStatistics_.lookup(entry_);

        if (entry_.varNo() == VarNo::GEOPOTENTIAL)
        {
            geopotential_ = entry_;
            status_ |= FOUND_GEOPOTENTIAL;

            if (entry_.prescribedError() == odb::MISSING_VALUE_REAL)
                entry_.datumStatus() |= DatumStatus::REJECTED;
        }
    }
}

/// @todo We have to do two passes in order to assign the surface pressure
/// errors in the same way as in the old system. This applies only to SYNOP
/// and METAR observations since their surface pressure errors are assigned
/// independently of the vertical coordinate and thus cannot be tabulated
/// in ErrorStatistics lookup table.

void PrescribedObsErrorAssigner::secondPass(Report& report)
{
    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);
        
        if (entry_.obsType() == ObsType::SYNOP)
        {
            if (entry_.varNo() == VarNo::SURFACE_PRESSURE)
            {
                if ((status_ & FOUND_GEOPOTENTIAL) == FOUND_GEOPOTENTIAL &&
                        geopotential_.prescribedError() != odb::MISSING_VALUE_REAL)
                    entry_.prescribedError() = geopotential_.prescribedError() * 1.225;
                else
                    entry_.prescribedError() = odb::MISSING_VALUE_REAL;

            }

            if (entry_.codeType() == CodeType::METAR) {
                if (entry_.varNo() == VarNo::SURFACE_PRESSURE) {
                    const double level = (entry_.obsValue() != odb::MISSING_VALUE_REAL)
                        ? entry_.obsValue()
                        : IcaoStandardAtmosphere::pressureAtHeight(entry_.verticalCoordinate() / GRAVITY);
                    entry_.prescribedError() = errorStatistics_.lookup(
                        entry_.codeType(), entry_.varNo(), entry_.latitude(), entry_.longitude(), level);
                }
            }
        }

    }
}

} // namespace cope
