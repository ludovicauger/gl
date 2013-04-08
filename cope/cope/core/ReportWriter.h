/// @file   ReportWriter.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportWriter_H
#define cope_core_ReportWriter_H

#include "oda.h"
#include "cope/core/ReportWriterIterator.h"

namespace cope {

/*! Provides ReportWriterIterator to write reports to ODB file.

    @ingroup core
*/
class ReportWriter
{
public:
    /// Allows writing reports to ODB file.
    typedef ReportWriterIterator iterator;

    /// Creates a new ReportWriter object for the given @p fileName.
    explicit ReportWriter(const std::string& fileName);

    /// Destroys ReportWriter object.
    ~ReportWriter();

    /// Returns iterator to the beginning of output file.
    iterator begin();

private:
    ReportWriter(const ReportWriter&);
    ReportWriter& operator=(const ReportWriter&);

    odb::Writer<> writer_;
};

} // namespace cope

#endif // cope_core_ReportWriter_H
