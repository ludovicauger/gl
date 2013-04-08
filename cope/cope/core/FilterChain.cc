/// @file   FilterChain.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/FilterChain.h"

#include "Exceptions.h"

#include "cope/core/ReportFilter.h"

namespace cope {

FilterChain::FilterChain()
  : filters_(0)
{}

FilterChain::~FilterChain()
{
    Filters::iterator it = filters_.begin();
    Filters::iterator end = filters_.end();
    for (; it != end; ++it) delete (*it);
}

void FilterChain::append(ReportFilter* filter)
{
    ASSERT(filter != 0);
    filters_.push_back(filter);
}
    
Report& FilterChain::operator()(Report& report)
{
    Filters::iterator it = filters_.begin();
    Filters::iterator end = filters_.end();

    for (; it != end; ++it)
    {
        ReportFilter* filter(*it);
        (*filter)(report);
    }

    return report;
}

} // namespace cope
