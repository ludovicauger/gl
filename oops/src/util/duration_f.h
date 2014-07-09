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

#ifndef UTIL_DURATION_F_H_
#define UTIL_DURATION_F_H_

#include "util/Duration.h"

namespace util {

// -----------------------------------------------------------------------------
// These functions provide a Fortran-callable interface to Duration
// -----------------------------------------------------------------------------

extern "C" {
  int64_t duration_int_f(const util::Duration *);
  int64_t duration_str_int_f(const char str[]);
  void duration_int_str_f(const int64_t &, char str[21]);
}

}  // namespace util
#endif  // UTIL_DURATION_F_H_
