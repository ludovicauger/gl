/// @file   ReportReader.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportReader_H
#define cope_core_ReportReader_H

#include "oda.h"
#include "cope/core/Report.h"
#include "cope/core/ReportReaderIterator.h"

namespace cope {

/*! Reads observation reports from ODB file.
 *
 *  @ingroup core
 */
class ReportReader
{
    typedef odb::Select Reader;
public:
    /// Allows to read reports from ODB file.
    typedef ReportReaderIterator iterator;

    /// Creates a new ReportReader object for the given @p fileName.
    explicit ReportReader(const std::string& fileName);

    /// Destroys ReportReader object.
    ~ReportReader();

    /// Returns iterator to the beginning of the ODB file.
    iterator begin();

    /// Returns iterator to the end of the ODB file.
    iterator end();

private:
    ReportReader(const ReportReader&);
    ReportReader& operator=(const ReportReader&);

    Reader reader_;
    Report report_;
};

} // namespace cope

#endif // cope_core_ReportReader_H
