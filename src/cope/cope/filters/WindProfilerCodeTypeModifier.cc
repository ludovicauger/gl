/// @file   WindProfilerCodeTypeModifier.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/WindProfilerCodeTypeModifier.h"

#include <sstream>

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/CodeType.h"

namespace cope {

namespace {
    ReportFilterMaker<WindProfilerCodeTypeModifier>
    factory("WindProfilerCodeTypeModifier");
}

WindProfilerCodeTypeModifier::WindProfilerCodeTypeModifier(const odb::MetaData& metaData)
  : entry_(metaData)
{}

void WindProfilerCodeTypeModifier::loadSettings(const Settings& settings)
{}

Report& WindProfilerCodeTypeModifier::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);
        modifyCodeType(entry_);
    }

    return report;
}

void WindProfilerCodeTypeModifier::modifyCodeType(Entry& entry)
{
    int stationNumber = 0;
    bool wasConverted = stationIdToNumber(entry.stationId(), stationNumber);

    if (wasConverted)
    {
        const int wmoBlock = stationNumber / 1000;

        switch (wmoBlock)
        {
            case 47:
                entry.codeType() = CodeType::JAPANESE_WIND_PROFILER;
                break;
            case 72: case 74: case 70:
                entry.codeType() = CodeType::AMERICAN_WIND_PROFILER;
                break;
        }
    }
}

bool WindProfilerCodeTypeModifier::stationIdToNumber(const char* stationId, int& number)
{
    std::istringstream iss(stationId);
    return !(iss >> std::dec >> number).fail();
}

} // namespace cope
