/// @file   DataRow.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_DataRow_H
#define cope_core_DataRow_H

#include "cope/core/DataRowState.h"

namespace cope {

/*! Represents a row of data of the report.
 *
 *  The DataRow class represents a proxy to the rows of data contained in the
 *  report. The DataRow object does @e not own the actual data but rather it
 *  only holds a reference to the data.
 *
 *  @ingroup core
 */
class DataRow
{
public:
    /// Represents state of the row.
    typedef DataRowState State;

    /// Creates a new data row.
    DataRow(double* data, size_t size)
      : data_(data),
        size_(size)
    {}

    /// Returns value of the given column.
    double* operator[](size_t columnIndex)
    { return data_ + columnIndex; }

    /// Returns value of the given column.
    const double* operator[](size_t columnIndex) const
    { return data_ + columnIndex; }

    /// Returns pointer to the continuous block of data.
    double* data() { return data_; }

    /// Returns pointer to the continuous block of data.
    const double* data() const { return data_; }

    /// Returns number of columns.
    size_t size() { return size_; }

    /// Returns iterator to the first column.
    double* begin() { return data_; }

    /// Returns iterator to the first column.
    const double* begin() const { return data_; }

    /// Returns iterator past the last column.
    double* end() { return data_ + size_; }

    /// Returns iterator past the last column.
    const double* end() const { return data_ + size_; }

    /// Returns state of the row.
    State& state() { return reinterpret_cast<State&>(data_[0]); }

    /// Returns state of the row.
    const State& state() const { return reinterpret_cast<const State&>(data_[0]); }

private:
    double* data_;
    size_t size_;
};

} // namespace cope

#endif // cope_core_DataRow_H
