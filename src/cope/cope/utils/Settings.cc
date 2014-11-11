/// @file   Settings.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/Settings.h"

#if !defined(__xlC__)
#include <boost/property_tree/json_parser.hpp>
#endif

namespace cope {

void loadSettings(const std::string& filename, Settings& settings)
{
#if !defined(__xlC__)
    boost::property_tree::json_parser::read_json(filename, settings);
#endif
}

} // namespace cope
