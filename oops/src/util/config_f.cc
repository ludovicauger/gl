/*
* Copyright 2011 ECMWF
* 
* This software was developed at ECMWF for evaluation
* and may be used for academic and research purposes only.
* The software is provided as is without any warranty.
* 
* This software can be used, copied and modified but not
* redistributed or sold. This notice must be reproduced
* on each copy made.
*/

#include "util/config_f.h"

#include <cstring>
#include <iostream>
#include <sstream>
#include <string>

namespace util {

// -----------------------------------------------------------------------------

bool config_empty_f(const Config & d) {
  return d.empty();
}

bool config_element_exists_f(const Config & d, const char str[]) {
  const std::string s(str);
  return d.elementExists(s);
}

int config_get_data_as_int_f(const Config & d, const char str[]) {
  const std::string s(str);
  std::istringstream is;
  is.str(d.getData(s));
  int i;
  is >> i;
  return i;
}

double config_get_data_as_double_f(const Config & d, const char str[]) {
  const std::string s(str);
  std::istringstream is;
  is.str(d.getData(s));
  double dd;
  is >> dd;
  return dd;
}

int config_get_data_length_f(const Config & d, const char str[]) {
  const std::string s(str);
  const std::string data(d.getData(s));
  return data.length();
}

void config_get_data_f(const Config & d, const char str[], char output[]) {
  const std::string s(str);
  const std::string data(d.getData(s));
  size_t lendata = data.size();
  strncpy(output, data.c_str(), lendata);
}

// -----------------------------------------------------------------------------

}  // namespace util
