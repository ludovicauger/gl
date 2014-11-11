/// @file   ReportReaderIterator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportReaderIterator_H
#define cope_core_ReportReaderIterator_H

#include "oda.h"

namespace cope {

class Report;

/*! Iterates over observation reports.
 *
 *  @ingroup core
 */
class ReportReaderIterator 
{
    typedef odb::Select::iterator Iterator;
public:
    ReportReaderIterator(Iterator begin, Iterator end, Report* report);

    ReportReaderIterator(Iterator end);

    ~ReportReaderIterator();

    ReportReaderIterator(const ReportReaderIterator&);

    ReportReaderIterator& operator=(const ReportReaderIterator&);

    bool operator!=(const ReportReaderIterator& end);

    ReportReaderIterator& operator++();

    Report& operator*() { return *report_; }

    ReportReaderIterator* operator->() { return this; };

    odb::MetaData& columns() { return it_->columns(); }

protected:
    void next();

private:
    Iterator it_;
    Iterator end_;
    size_t seqNoIndex_;
    double seqNoValue_;
    size_t entryNoIndex_;
    double entryNoValue_;
    bool done_;
    Report* report_;
};

} // namespace cope

#endif // cope_core_ReportReaderIterator_H
