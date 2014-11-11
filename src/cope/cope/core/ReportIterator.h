/// @file   ReportIterator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportIterator_H
#define cope_core_ReportIterator_H

#include <cstddef>

namespace cope {

/*! Iterates on Report rows.

    @ingroup core
*/
class ReportIterator
{
public:
    ReportIterator(double* data, size_t rowSize, unsigned int rowCount);

    ReportIterator();

    ReportIterator(const ReportIterator& other);

    ~ReportIterator();

    ReportIterator& operator=(const ReportIterator& other);

    bool operator!=(const ReportIterator& end);

    ReportIterator& operator++();

    double* operator*() { return data_ + (rowIndex_ * rowSize_); }

    ReportIterator* operator->() { return this; }

    double* data() { return data_ + (rowIndex_ * rowSize_); }

    size_t size() { return rowSize_; }

private:
    double* data_;
    size_t rowSize_;
    unsigned int rowCount_;
    unsigned int rowIndex_;
};

} // namespace cope

#endif // cope_core_ReportIterator_H
