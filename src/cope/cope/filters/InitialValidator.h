/// @file   InitialValidator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_InitialValidator_H
#define cope_filters_InitialValidator_H

#include "cope/utils/Accessors.h"
#include "cope/filters/DateTimeValidator.h"
#include "cope/filters/LatLonValidator.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Preliminary checks of latitude, longitude, date and time values.
 * 
 *  Latitudes and longitudes are checked to be in range -90, 90 degrees and -180,
 *  180 degrees respectively. If either of the values is missing, the observation
 *  is rejected.
 *
 *  @deprecated To be explicitly substituted by DateTimeValidator and LatLonValidator.
 * 
 *  @ingroup filters
 */
class InitialValidator : public ReportFilter
{
public:
    explicit InitialValidator(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    DateTimeValidator dateTimeValidator_;
    LatLonValidator latLonValidator_;
};

} // namespace cope

#endif // cope_filters_InitialValidator_H
