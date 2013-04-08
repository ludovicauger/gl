/// @file   HeightToPressureConverter.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_HeightToPressureConverter_H
#define cope_filters_HeightToPressureConverter_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Converts vertical coordinate from height (m) to pressure (Pa) using ICAO
    Standard Atmosphere.
   
    @ingroup filters
*/
class HeightToPressureConverter : public ReportFilter
{
    typedef EntryMaker<VerticalCoordinateAccessor,
            VerticalCoordinateTypeAccessor, DatumStatusAccessor> Entry;
public:
    explicit HeightToPressureConverter(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    void operator()(double* data);
    static void convertHeightToPressure(Entry& entry);

    Entry entry_;
};

} // namespace cope

#endif // cope_filters_HeightToPressureConverter_H
