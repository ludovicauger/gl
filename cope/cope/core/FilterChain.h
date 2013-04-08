/// @file   FilterChain.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_FilterChain_H
#define cope_core_FilterChain_H

#include <list>

namespace cope {

class Report;
class ReportFilter;

/// This is a container class for a chain of report filters.

class FilterChain
{
    typedef std::list<ReportFilter*> Filters;
public:
    FilterChain();
    ~FilterChain();

    /// Appends new filter at the end of the filter chain.
    ///
    /// Filters in the chain are applied in the same order in which they
    /// were registered.
    ///
    /// @note FilterChain assumes ownership of registered filters (i.e. it will
    /// delete all the filters when the chains's destructor is called).
    ///
    /// @param filter A filter to be registered with the chain.

    void append(ReportFilter* filter);

    /// Apply all filters in the pipeline on given observation.
    /// @param report An observation report to be filtered.

    Report& operator()(Report& report);

private:
    FilterChain(const FilterChain&);
    FilterChain& operator=(const FilterChain&);

    Filters filters_;
};

} // namespace cope

#endif // cope_core_FilterChain_H
