/// @file   BarometerHeightAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_BarometerHeightAssigner_H
#define cope_filters_BarometerHeightAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

class Report; 

/*! Assigns barometer instrument height.
 *  @note Supports SHIP and DRIBU reports.
 *  @ingroup filters
 */
class BarometerHeightAssigner : public ReportFilter
{
    typedef EntryMaker<BarometerHeightAccessor, ObsTypeAccessor,
            CodeTypeAccessor> Entry;
public:
    BarometerHeightAssigner(const odb::MetaData& metaData);
    ~BarometerHeightAssigner();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    static const double DRIBU_BAROMETER_HEIGHT;
    static const double SHIP_BAROMETER_HEIGHT;
    static double determineBarometerHeight(const Entry& entry);

    Entry entry_;
};


} // namespace cope

#endif // cope_filters_BarometerHeightAssigner_H

