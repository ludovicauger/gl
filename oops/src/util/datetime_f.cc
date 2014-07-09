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

#include "util/datetime_f.h"

#include <cstring>
#include <string>

#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace util {

// -----------------------------------------------------------------------------

util::DateTime * datetime_construct_f(const char str[]) {
  std::string s(str);
  return new util::DateTime(s);
}

// -----------------------------------------------------------------------------

void datetime_set_f(const char str[], util::DateTime * dd) {
  std::string s(str);
  const util::DateTime dtmp(s);
  *dd = dtmp;
}

// -----------------------------------------------------------------------------

void datetime_destruct_f(util::DateTime * dd) {
  delete dd;
}

// -----------------------------------------------------------------------------

void datetime_string_f(const util::DateTime * dd, char cstr[21]) {
  const std::string ss(dd->toString());
  ASSERT(ss.length() < 21);
//  snprintf(cstr, sizeof(cstr), ss.c_str());
  std::strcpy(cstr, ss.c_str());
}

// -----------------------------------------------------------------------------

int64_t datetime_diff_f(const util::DateTime * dt1,
                        const util::DateTime * dt2) {
  const util::Duration dd = *dt1 - *dt2;
  return dd.toSeconds();
}

// -----------------------------------------------------------------------------

void datetime_update_f(util::DateTime * tt, const int64_t & dt) {
  const util::Duration dd(dt);
  *tt += dd;
}

// -----------------------------------------------------------------------------

}  // namespace util
