/// @file   Report.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/Report.h"

namespace cope {

Report::Report(const odb::MetaData& metaData)
  : data_(0),
    metaData_(metaData),
    rowSize_(metaData.size()),
    rowCount_(0)
{}

Report::~Report()
{}

} // namespace cope
