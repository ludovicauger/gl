/// @file   FinalChecker.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_FinalChecker_H
#define cope_filters_FinalChecker_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Rejects report entries with unset observation value. 
/// @ingroup filters

class FinalChecker : public ReportFilter
{
    typedef EntryMaker<ObsValueAccessor, DatumStatusAccessor,
            AnalysisDepartureAccessor, FirstGuessDepartureAccessor,
            CodeTypeAccessor, DatumRdbFlagAccessor, FinalErrorAccessor,
            PrescribedErrorAccessor, PersistenceErrorAccessor,
            FirstGuessErrorAccessor> Entry;
public:
    explicit FinalChecker(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    static void doFinalCheck(Entry& entry);
    static void setDepartures(Entry& entry);
    static void resetDatumRdbFlag(Entry& entry);
    static void initializeErrors(Entry& entry);

private:
    Entry entry_;
};

} // namespace cope

#endif // cope_FinalChecker_H
