/// @file   ReportReader.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/ReportReader.h"
#include "cope/core/ReportReaderIterator.h"

namespace cope {

ReportReader::ReportReader(const std::string& fileName)
  : reader_("select * from \"" + fileName + "\";"),
    report_(reader_.begin()->columns())
{}

ReportReader::~ReportReader()
{}

ReportReader::iterator ReportReader::begin()
{
    return ReportReaderIterator(reader_.begin(), reader_.end(), &report_);
}

ReportReader::iterator ReportReader::end()
{
    return ReportReaderIterator(reader_.end());
}

} // namespace cope
