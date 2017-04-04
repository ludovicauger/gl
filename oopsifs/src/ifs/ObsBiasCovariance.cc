

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsBiasIncrement.h"
#include "ifs/IfsFortran.h"
#include "ifs/ObsBiasCovariance.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBiasCovariance::ObsBiasCovariance(const eckit::Configuration & conf) : conf_(conf) {
  Log::trace() << "ObsBiasCovariance::ObsBiasCovariance(const eckit::Configuration & conf)" << std::endl;
}

void linearize(const ObsBias & x) {
 Log::trace() << "ObsBiasCovariance::linearize NOT IMPLEMENTED" << std::endl; 
}

// -----------------------------------------------------------------------------
void ObsBiasCovariance::multiply(const ObsBiasIncrement & dxin, ObsBiasIncrement & dxout) const {
   Log::trace() << "ObsBiasCovariance::multiply" << std::endl; 
   ifs_error_covariance_param_mult_f90(dxin.toFortran(), dxout.toFortran());
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::inverseMultiply(const ObsBiasIncrement & dxin, ObsBiasIncrement & dxout) const {
   Log::trace() << "ObsBiasCovariance::inverseMultiply" << std::endl; 
  ifs_error_covariance_param_invmult_f90(dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------
void ObsBiasCovariance::print(std::ostream & os) const {
  os << "ObsBiasCovariance::print not implemented yet.";
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::randomize(ObsBiasIncrement & dx) const {
 Log::trace() << "ObsBiasCovariance::randomize NOT IMPLEMENTED " << std::endl;
//  ifs_error_covariance_param_randomize_f90(dx.toFortran());
}

}  // namespace ifs
