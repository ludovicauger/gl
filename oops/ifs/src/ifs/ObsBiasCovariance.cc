
#include "ifs/ObsBiasCovariance.h"

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsBiasIncrement.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBiasCovariance::ObsBiasCovariance(const eckit::Configuration & conf) : conf_(conf) {
//  ASSERT(conf.empty());
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::multiply(const ObsBiasIncrement & dxin,
                                 ObsBiasIncrement & dxout) const {
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::inverseMultiply(const ObsBiasIncrement & dxin,
                                        ObsBiasIncrement & dxout) const {
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::print(std::ostream & os) const {
  os << "ObsBiasCovariance::print not implemented yet.";
}
// -----------------------------------------------------------------------------
}  // namespace ifs
