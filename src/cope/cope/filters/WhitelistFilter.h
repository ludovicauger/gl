/// @file   WhitelistFilter.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_WhitelistFilter_H
#define cope_filters_WhitelistFilter_H

#include "cope/core/ReportFilter.h"
#include "cope/utils/Accessors.h"
#include "cope/utils/Whitelist.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Provides basic whitelisting facility based on [@c codetype, @c varno]
/// lookup table.
/// @ingroup filters

class WhitelistFilter : public ReportFilter
{
    typedef EntryMaker<CodeTypeAccessor, VarNoAccessor,
            DatumStatusAccessor> Entry;
public:
    WhitelistFilter(const odb::MetaData& metaData);
    WhitelistFilter(const odb::MetaData& metaData, Whitelist& whitelist);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    void applyWhitelist(Entry& entry);

private:
    Entry entry_;
    Whitelist table_;
};

} // namespace cope

#endif // cope_filters_WhitelistFilter_H
