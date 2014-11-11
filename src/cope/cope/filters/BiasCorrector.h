/// @file   BiasCorrector.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_BiasCorrector_H
#define cope_filters_BiasCorrector_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Accessors.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Applies conventional bias correction.

    @ingroup filters
 */
class BiasCorrector : public ReportFilter
{
    typedef EntryMaker<ObsValueAccessor, BiasCorrectionAccessor,
            DatumEvent2Accessor> Entry;
public:
    explicit BiasCorrector(const odb::MetaData& metaData);

    Report& operator()(Report& report);

    void loadSettings(const Settings& settings) {}

private:
    static void applyBiasCorrection(Entry& entry);

private:
    Entry entry_;
};

} // namespace cope

#endif // cope_filters_BiasCorrector_H
