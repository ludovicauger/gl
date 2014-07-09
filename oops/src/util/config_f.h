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

#ifndef UTIL_CONFIG_F_H_
#define UTIL_CONFIG_F_H_

#include<istream>

#include "util/Config.h"

// -----------------------------------------------------------------------------
// These functions provide a Fortran-callable interface to Config.
// -----------------------------------------------------------------------------

namespace util {

extern "C" {
  bool config_empty_f(const Config & d);
  bool config_element_exists_f(const Config & d, const char str[]);
  int config_get_data_as_int_f(const Config & d, const char str[]);
  double config_get_data_as_double_f(const Config & d, const char str[]);
  int config_get_data_length_f(const Config & d, const char str[]);
  void config_get_data_f(const Config & d, const char str[], char output[]);
}

}  // namespace util

#endif  // UTIL_CONFIG_F_H_
