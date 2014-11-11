/// @file   LatLonValidator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/LatLonValidator.h"

#include "Exceptions.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"

namespace cope {

namespace { ReportFilterMaker<LatLonValidator> factory("LatLonValidator"); }

LatLonValidator::LatLonValidator(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& LatLonValidator::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        bool isValid = validateEntry(entry_);

        if (!isValid)
        {
            throw UserError("Invalid lat-lon coordinate(s)!");
        }
    }

    return report;
}

bool LatLonValidator::validateEntry(Entry& entry)
{
    bool isValidLat = validateLat(entry.latitude());
    bool isValidLon = validateLon(entry.longitude());

    return isValidLat && isValidLon;
}

bool LatLonValidator::validateLat(double lat)
{
    bool isNotMissing = (lat != odb::MISSING_VALUE_REAL);
    bool hasValidRange = (lat >= -90.0) && (lat <= 90.0);
    
    return isNotMissing && hasValidRange;
}

bool LatLonValidator::validateLon(double lon)
{
    bool isNotMissing = (lon != odb::MISSING_VALUE_REAL);
    bool hasValidRange = (lon >= -180.0) && (lon <= 180.0);
    
    return isNotMissing && hasValidRange;
}

} // namespace cope
