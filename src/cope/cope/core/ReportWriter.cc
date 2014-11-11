/// @file   ReportWriter.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/ReportWriter.h"
#include "cope/core/ReportWriterIterator.h"

namespace cope {

ReportWriter::ReportWriter(const std::string& fileName)
  : writer_(fileName)
{}

ReportWriter::~ReportWriter()
{}

ReportWriterIterator ReportWriter::begin()
{
    return ReportWriterIterator(writer_.begin());
}

} // namespace cope
