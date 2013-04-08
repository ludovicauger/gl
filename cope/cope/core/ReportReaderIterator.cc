/// @file   ReportReaderIterator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/ReportReaderIterator.h"

#include "cope/core/Report.h"
#include "cope/core/DataRow.h"

namespace cope {

ReportReaderIterator::ReportReaderIterator(Iterator begin, Iterator end, Report* report)
  : it_(begin),
    end_(end),
    seqNoIndex_(it_->columns().columnIndex("seqno")),
    seqNoValue_(it_->data()[seqNoIndex_]),
    entryNoIndex_(it_->columns().columnIndex("entryno")),
    entryNoValue_(-1),
    done_(false),
    report_(report)
{
    next();
}

ReportReaderIterator::ReportReaderIterator(Iterator end)
  : it_(end),
    end_(end),
    seqNoIndex_(0),
    seqNoValue_(0),
    entryNoIndex_(0),
    entryNoValue_(0),
    done_(true),
    report_(0)
{}

ReportReaderIterator::~ReportReaderIterator()
{}

ReportReaderIterator::ReportReaderIterator(const ReportReaderIterator& other)
  : it_(other.it_),
    end_(other.end_),
    seqNoIndex_(other.seqNoIndex_),
    seqNoValue_(other.seqNoValue_),
    entryNoIndex_(other.entryNoIndex_),
    entryNoValue_(other.entryNoValue_),
    done_(other.done_),
    report_(other.report_)
{}

ReportReaderIterator& ReportReaderIterator::operator=(const ReportReaderIterator& other)
{
    if (this == &other)
        return *this;

    it_ = other.it_;
    end_ = other.end_;
    seqNoIndex_ = other.seqNoIndex_;
    seqNoValue_ = other.seqNoValue_;
    entryNoIndex_ = other.entryNoIndex_;
    entryNoValue_ = other.entryNoValue_;
    done_ = other.done_;
    report_ = other.report_;

    return *this;
}

bool ReportReaderIterator::operator!=(const ReportReaderIterator& end)
{
    ASSERT(end.report_ == 0);
    return !done_;
}

ReportReaderIterator& ReportReaderIterator::operator++()
{
    if (it_ != end_)
        next();
    else
        done_ = true;

    return *this;
} 

void ReportReaderIterator::next()
{
    report_->resize(0);

    for (; (it_ != end_) && (it_->data()[seqNoIndex_] == seqNoValue_)
            && (it_->data()[entryNoIndex_] > entryNoValue_); ++it_)
    {
        entryNoValue_ = it_->data()[entryNoIndex_];
        DataRow row(const_cast<double*>(it_->data()), it_->columns().size());
        report_->append(row);
    }

    seqNoValue_ = it_->data()[seqNoIndex_];
    entryNoValue_ = -1;
}

} // namespace cope
