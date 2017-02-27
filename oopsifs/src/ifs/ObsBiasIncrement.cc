
#include "ifs/ObsBiasIncrement.h"

#include <iostream>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/ObsBias.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const eckit::Configuration &) {}
// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const ObsBiasIncrement & other, const bool) {}
// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const ObsBiasIncrement &, const eckit::Configuration &) {}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::diff(const ObsBias & b1, const ObsBias & b2) {}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::zero() {}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator=(const ObsBiasIncrement & rhs) {
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator+=(const ObsBiasIncrement & rhs) {
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator-=(const ObsBiasIncrement & rhs) {
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator*=(const double fact) {
  return *this;
}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::axpy(const double fact, const ObsBiasIncrement & rhs) {}
// -----------------------------------------------------------------------------
double ObsBiasIncrement::dot_product_with(const ObsBiasIncrement & rhs) const {
  double zz = 0.0;
  return zz;
}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::print(std::ostream & os) const {
  os << "ObsBiasIncrement::print not implemented yet.";
}
// -----------------------------------------------------------------------------
}  // namespace ifs
