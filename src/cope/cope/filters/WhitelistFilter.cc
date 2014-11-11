/// @file   WhitelistFilter.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/WhitelistFilter.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/DatumStatus.h"

namespace cope {

namespace { ReportFilterMaker<WhitelistFilter> factory("WhitelistFilter"); }

WhitelistFilter::WhitelistFilter(const odb::MetaData& metaData)
  : entry_(metaData),
    table_()
{}

WhitelistFilter::WhitelistFilter(const odb::MetaData& metaData,
        Whitelist& whitelist)
  : entry_(metaData),
    table_(whitelist)
{}

Report& WhitelistFilter::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        applyWhitelist(entry_);
    }

    return report;
}

void WhitelistFilter::applyWhitelist(Entry& entry)
{
    bool isWhitelisted = table_[entry.varNo()][entry.codeType()];

    if (!isWhitelisted)
    {
        entry.datumStatus() |= DatumStatus::REJECTED;
    }
}

} // namespace cope
