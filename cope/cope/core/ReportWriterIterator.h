/// @file   ReportWriterIterator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportWriterIterator_H
#define cope_core_ReportWriterIterator_H

#include "oda.h"

namespace cope {

class Report;

/*! Writes reports to ODB file.
    @ingroup core
*/
class ReportWriterIterator
{
public:
    ReportWriterIterator(odb::Writer<>::iterator it);

    ReportWriterIterator(const ReportWriterIterator& other);

    ~ReportWriterIterator();

    ReportWriterIterator& operator=(const ReportWriterIterator& other);

    // NOTE: We don't need to increment it_ here since it is incremented
    // on every report assignment.
    ReportWriterIterator& operator++() { return *this; }

    ReportWriterIterator& operator*() { return *this; }

    ReportWriterIterator* operator->() { return this; }

    ReportWriterIterator& operator=(Report& report);

    odb::MetaData& columns() { return it_->columns(); }

    void writeHeader() { it_->writeHeader(); }

private:
    odb::Writer<>::iterator it_;
};

} // namespace cope

#endif // cope_core_ReportWriterIterator_H
