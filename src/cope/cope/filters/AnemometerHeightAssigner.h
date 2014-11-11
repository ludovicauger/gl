/// @file   AnemometerHeightAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_AnemometerHeightAssigner_H
#define cope_filters_AnemometerHeightAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

class Report; 

/*! Assigns anemometer instrument height.
 *  @note Supports SHIP and DRIBU reports.
 *  @ingroup filters
 */
class AnemometerHeightAssigner : public ReportFilter
{
    typedef EntryMaker<AnemometerHeightAccessor, ObsTypeAccessor,
            CodeTypeAccessor, StationTypeAccessor, StationIdAccessor> Entry;
public:
    AnemometerHeightAssigner(const odb::MetaData& metaData);
    ~AnemometerHeightAssigner();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    static const double DRIBU_ANEMOMETER_HEIGHT;
    static const double SHIP_ANEMOMETER_HEIGHT;
    static double determineAnemometerHeight(const Entry& entry);

    Entry entry_;
};


} // namespace cope

#endif // cope_filters_AnemometerHeightAssigner_H

