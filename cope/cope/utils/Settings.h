/// @file   Settings.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_Settings_H
#define cope_utils_Settings_H

#include <string>

#if !defined(__xlC__)
#include <boost/property_tree/ptree.hpp>
#endif

namespace cope {

#if defined(__xlC__)
class Settings {};
#else
typedef boost::property_tree::ptree Settings;
#endif

void loadSettings(const std::string& filename, Settings& settings);

} // namespace cope

#endif // cope_utils_Settings_H
