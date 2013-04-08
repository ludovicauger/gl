/// @file   FinalObsErrorAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_common_FinalObsErrorAssigner_H
#define cope_common_FinalObsErrorAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Computes and assigns final observation error.
 *
 *  The final observation error is computed as a square root of persistence
 *  and prescribed observation error.
 *
 *  @ingroup filters
 */
class FinalObsErrorAssigner : public ReportFilter
{
    typedef EntryMaker<PrescribedErrorAccessor, PersistenceErrorAccessor,
            FinalErrorAccessor> Entry;
public:
    explicit FinalObsErrorAssigner(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

protected:
    static void assignFinalObsError(Entry& entry);
    static double computeFinalObsError(double first, double second);

private:
    Entry entry_;
};

} // namespace cope

#endif // cope_common_FinalObsErrorAssigner_H
