/// @file   InstrumentTypeAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_InstrumentTypeAssigner_H
#define cope_filters_InstrumentTypeAssigner_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Accessors.h"
#include "cope/utils/LookupTable.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Assigns observation instrument type.
 *
 *  @ingroup filters
 */
class InstrumentTypeAssigner : public ReportFilter
{
    typedef EntryMaker<ObsTypeAccessor, CodeTypeAccessor,
            InstrumentTypeAccessor> Entry;
    typedef CodeTypeLookupTable<int> LookupTable;
public:
    explicit InstrumentTypeAssigner(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    void assignInstrumentType(Entry& entry);

    Entry entry_;
    LookupTable table_;
};

} // namespace cope

#endif // cope_filters_InstrumentTypeAssigner_H
