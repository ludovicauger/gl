/// @file   ReportIterator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/ReportIterator.h"

#include "Exceptions.h"

namespace cope {

ReportIterator::ReportIterator(double* data, size_t rowSize,
        unsigned int rowCount)
  : data_(data),
    rowSize_(rowSize),
    rowCount_(rowCount),
    rowIndex_(0)
{}

ReportIterator::ReportIterator()
  : data_(0),
    rowSize_(0),
    rowCount_(0),
    rowIndex_(0)
{}

ReportIterator::ReportIterator(const ReportIterator& other)
  : data_(other.data_),
    rowSize_(other.rowSize_),
    rowCount_(other.rowCount_),
    rowIndex_(other.rowIndex_)
{}

ReportIterator::~ReportIterator()
{}

ReportIterator& ReportIterator::operator=(const ReportIterator& other)
{
    if (this == &other)
        return *this;

    data_ = other.data_;
    rowSize_ = other.rowSize_;
    rowCount_ = other.rowCount_;
    rowIndex_ = other.rowIndex_;

    return *this;
}

bool ReportIterator::operator!=(const ReportIterator& end)
{
    ASSERT(end.data_ == 0);
    return (rowIndex_ < rowCount_);
}

ReportIterator& ReportIterator::operator++()
{
    ++rowIndex_;
    return *this;
}

} // namespace cope
