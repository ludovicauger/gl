/// @file   DataTableRange.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/data/DataTableRange.h"

#include <iterator>

DataTableRange::DataTableRange(const iterator& begin, const iterator& end)
  : begin_(begin),
    end_(end)
{}

bool DataTableRange::operator==(const DataTableRange& other) const
{
    if (this == &other)
        return true;

    return (begin_ == other.begin_) && (end_ == other.end_);
}

void DataTableRange::advance(size_t distance)
{
    std::advance(begin_, distance);
    std::advance(end_, distance);
}
