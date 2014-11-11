/// @file   DataTableRange.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef DATATABLERANGE_H_
#define DATATABLERANGE_H_

#include "cope/data/DataTable.h"

/*! Represents a range of rows in a table.
 *
 *  @ingroup data
 */
class DataTableRange
{
public:
    typedef DataTable::iterator iterator;

    /// Creates a new range object.
    DataTableRange(const iterator& begin, const iterator& end);

    /// Returns iterator to the first row of the range.
    iterator begin() const { return begin_; }

    /// Returns iterator past the last row of the range.
    iterator end() const { return end_; }

    /// Returns number of rows in the range.
    size_t size() const { return std::distance(begin_, end_); }

    /// Returns @c true if there are no rows in the range.
    bool empty() const { return (begin_ == end_); }

    /// Returns @c true if the range is equal to the @p other range.
    bool operator==(const DataTableRange& other) const;

    /// Advances bounding iterators by the given @p distance.
    void advance(size_t distance);

private:
    DataTable::iterator begin_;
    DataTable::iterator end_;
};

#endif // DATATABLERANGE_H_
