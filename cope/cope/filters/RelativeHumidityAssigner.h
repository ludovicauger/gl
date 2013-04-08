/// @file   RelativeHumidityAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_RelativeHumidityAssigner_H
#define cope_filters_RelativeHumidityAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Computes and assigns relative humidity.
 *
 *  Relative humidity is computed from air temperature and dew point
 *  measurements. If either of the two is missing relative humidity
 *  is is not computed and its value is set to missing value.
 *
 *  @note This filter also computes relative humidity error since it
 *  depends on the observed temperature and this computation cannot be
 *  easily used in ErrorStatistics class.
 *
 *  @ingroup filters
 */
class RelativeHumidityAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor, ObsValueAccessor,
            DatumRdbFlagAccessor, PrescribedErrorAccessor> Entry;
public:
    RelativeHumidityAssigner(const odb::MetaData& metaData);
    ~RelativeHumidityAssigner();
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    enum Status
    {
        FOUND_TEMPERATURE = 0x01,
        FOUND_DEW_POINT = 0x02,
        FOUND_RELATIVE_HUMIDITY = 0x04,
        FOUND_ALL = (FOUND_TEMPERATURE | FOUND_DEW_POINT |
                     FOUND_RELATIVE_HUMIDITY),
    };

    enum {
        FLAG_LIMIT = (2 << 18)
    };

    void scanReportEntries(Report& report);
    void assignRelativeHumidity();
    void assignRelativeHumidityError();

    unsigned int status_;
    Entry entry_;
    Entry temperature_;
    Entry dewPoint_;
    Entry relativeHumidity_;
};

} // namespace cope

#endif // cope_filters_RelativeHumidityAssigner_H
