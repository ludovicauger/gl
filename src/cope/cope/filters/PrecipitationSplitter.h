/// @file   PrecipitationSplitter.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_PrecipitationSplitter_H
#define cope_filters_PrecipitationSplitter_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Splits total precipitation into rainfall and snowfall part.
/// @ingroup filters

class PrecipitationSplitter : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor, ObsValueAccessor,
        DatumRdbFlagAccessor> Entry;
public:
    PrecipitationSplitter(const odb::MetaData& metaData);
    ~PrecipitationSplitter();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    enum Status
    {
        FOUND_DURATION = 0x01,
        FOUND_RAINFALL = 0x02,
        FOUND_SNOWFALL = 0x04,
        FOUND_TEMPERATURE = 0x08,
        FOUND_ALL_INPUTS = (FOUND_DURATION | FOUND_RAINFALL | FOUND_TEMPERATURE)
    };

    enum PrecipitationType
    {
        SNOWFALL,
        RAINFALL,
        MIXED,
        UNKNOWN,
    };

    void scanReportEntries(Report& report);
    void assignRainfallAndSnowfall();
    double compute6hrPrecipitation() const;

    static int determinePrecipitationType(double precipitation,
            double temperatureAt2m);

    Entry entry_;
    Entry duration_;
    Entry rainfall_;
    Entry snowfall_;
    Entry temperature_;
    unsigned int status_;
};

} // namespace cope

#endif // cope_filters_PrecipitationSplitter_H
