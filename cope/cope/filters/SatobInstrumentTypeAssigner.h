/// @file   SatobInstrumentTypeAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_SatobInstrumentTypeAssigner_H
#define cope_filters_SatobInstrumentTypeAssigner_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Accessors.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Assigns observation instrument type.
 *
 *  @ingroup filters
 */
class SatobInstrumentTypeAssigner : public ReportFilter
{
    typedef EntryMaker<ObsTypeAccessor, SatelliteIdentifierAccessor,
            InstrumentTypeAccessor> Entry;
public:
    explicit SatobInstrumentTypeAssigner(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    void assignInstrumentType(Entry& entry);

    enum {
        SATOB_METEOSAT_LIMIT = 100,
        SATOB_JAPAN_LIMIT = 200,
        SATOB_GEOS_LIMIT = 300,
        SATOB_INDIAN_LOWER_LIMIT = 400,
        SATOB_INDIAN_UPPER_LIMIT = 500,
        SATOB_TERRA = 783,
        SATOB_AQUA = 784,
    };

    Entry entry_;
};

} // namespace cope

#endif // cope_filters_SatobInstrumentTypeAssigner_H
