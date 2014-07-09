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

#include "util/duration_f.h"

#include <cstring>
#include <string>

#include "util/Duration.h"
#include "util/asser1.h"

namespace util {

// -----------------------------------------------------------------------------

int64_t duration_str_int_f(const char str[]) {
  std::string s(str);
  util::Duration d(s);
  return d.toSeconds();
}

// -----------------------------------------------------------------------------

int64_t duration_int_f(const util::Duration * dt) {
  return dt->toSeconds();
}

// -----------------------------------------------------------------------------

void duration_int_str_f(const int64_t & dt, char str[21]) {
  util::Duration d(dt);
  std::string s(d.toString());
  ASSERT(s.length() < 21);
//  snprintf(str, sizeof(str), s.c_str());
  std::strcpy(str, s.c_str());
}

// -----------------------------------------------------------------------------

}  // namespace util
