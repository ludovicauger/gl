/// @file   ReportWriterIterator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/ReportWriterIterator.h"
#include "cope/core/Report.h"

namespace cope {

ReportWriterIterator::ReportWriterIterator(odb::Writer<>::iterator it)
  : it_(it)
{}

ReportWriterIterator::ReportWriterIterator(const ReportWriterIterator& other)
  : it_(other.it_)
{}

ReportWriterIterator::~ReportWriterIterator()
{}

ReportWriterIterator& ReportWriterIterator::operator=(const ReportWriterIterator& other)
{
    if (this == &other)
        return *this;

    it_ = other.it_;

    return *this;
}

ReportWriterIterator& ReportWriterIterator::operator=(Report& report)
{
    for (Report::iterator it(report.begin()); it != report.end(); ++it)
    {
        copy(it->data(), it->data() + it->size(), it_->data());
        ++it_;
    }

    return *this;
}

} // namespace cope
