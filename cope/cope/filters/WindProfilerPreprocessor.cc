/// @file   WindProfilerPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/WindProfilerPreprocessor.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/CodeType.h"

namespace cope {

namespace { ReportFilterMaker<WindProfilerPreprocessor> factory("profiler"); }

WindProfilerPreprocessor::WindProfilerPreprocessor(const odb::MetaData& metaData)
  : entry_(metaData),
    ewp_(metaData),
    awp_(metaData)
{}

Report& WindProfilerPreprocessor::operator()(Report& report)
{
    entry_.wrap(*report.begin());

    switch (entry_.obsType())
    {
        case ObsType::PILOT:
            switch (entry_.codeType())
            {
                case CodeType::EUROPEAN_WIND_PROFILER:
                    ewp_(report);
                    break;

                case CodeType::AMERICAN_WIND_PROFILER:
                    awp_(report);
                    break;
            }
            break;
    }

    return report;
}

} // namespace cope
