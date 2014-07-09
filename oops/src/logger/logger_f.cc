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

#include "logger/logger_f.h"

#include <string>

#include "logger/Logger.h"

namespace logger {

// -----------------------------------------------------------------------------

void logger_f(const char str[], const int & cat) {
  logger::Category lcat = static_cast<Category>(cat);  // dodgy cast int->enum!

  if (logger::Logger::selected(lcat)) {
    logger::Logger().get(lcat) << str;
  }
}

// -----------------------------------------------------------------------------

int logger_lookup_f(const char str[]) {
  int icat = -1;
  std::string s(str);
  logger::Category cat;
  bool lfound = Logger::lookup(s, cat);
  if (lfound) icat = cat;  // dodgy conversion: enum to int!
  return icat;
}

// -----------------------------------------------------------------------------

}  // namespace logger
