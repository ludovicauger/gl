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

#include "model/ObsBias.h"

#include <iostream>
#include <sstream>
#include <string>

#include "logger/Logger.h"
#include "model/ObsBiasIncrement.h"
#include "util/Config.h"
#include "util/asser1.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBias::ObsBias(const util::Config & conf) {
  ASSERT(conf.empty());
}
// -----------------------------------------------------------------------------
ObsBias::ObsBias(const ObsBias & other, const bool copy) {}
// -----------------------------------------------------------------------------
ObsBias & ObsBias::operator+=(const ObsBiasIncrement & dx) {
  return *this;
}
// -----------------------------------------------------------------------------
std::ostream & operator<<(std::ostream & outs, const ObsBias & self) {
  return outs;
}
// -----------------------------------------------------------------------------
}  // namespace ifs

