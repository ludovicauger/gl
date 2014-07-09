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

#ifndef UTIL_DATETIME_F_H_
#define UTIL_DATETIME_F_H_

#include "util/DateTime.h"

namespace util {

// -----------------------------------------------------------------------------
// These functions provide a Fortran-callable interface to DateTime
// -----------------------------------------------------------------------------

extern "C" {
  util::DateTime * datetime_construct_f(const char str[]);
  void datetime_set_f(const char str[], util::DateTime *);
  void datetime_destruct_f(util::DateTime *);
  void datetime_string_f(const util::DateTime *, char str[21]);
  int64_t datetime_diff_f(const util::DateTime *, const util::DateTime *);
  void datetime_update_f(util::DateTime *, const int64_t &);
}

}  // namespace util
#endif  // UTIL_DATETIME_F_H_
