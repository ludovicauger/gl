/// @file   LatLonValidator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_LatLonValidator_H
#define cope_filters_LatLonValidator_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

class LatLonValidator : public ReportFilter
{
    typedef EntryMaker<LatitudeAccessor, LongitudeAccessor> Entry;
public:
    explicit LatLonValidator(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    static bool validateEntry(Entry& entry);
    static bool validateLat(double lat);
    static bool validateLon(double lon);

private:
    Entry entry_;
};

} // namespace cope

#endif // cope_filters_LatLonValidator_H
