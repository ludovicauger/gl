
#include "ifs/ObsBias.h"

#include <iostream>
#include <sstream>
#include <string>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/ObsBiasIncrement.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBias::ObsBias(const eckit::Configuration & conf) {
//  ASSERT(conf.empty());
}
// -----------------------------------------------------------------------------
ObsBias::ObsBias(const ObsBias & other, const bool copy) {}
// -----------------------------------------------------------------------------
ObsBias & ObsBias::operator+=(const ObsBiasIncrement & dx) {
  return *this;
}
// -----------------------------------------------------------------------------
void ObsBias::print(std::ostream & os) const {
  os << "ObsBias::print not implemented yet.";
}
// -----------------------------------------------------------------------------
}  // namespace ifs

