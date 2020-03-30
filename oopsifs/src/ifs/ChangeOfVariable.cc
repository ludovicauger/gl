
#include "ifs/ChangeOfVariable.h"

#include "ifs/IfsFortran.h"
#include "ifs/IfsTraits.h"
#include "ifs/IncrementIFS.h"
#include "ifs/StateIFS.h"
#include "eckit/config/Configuration.h"
#include "util/Logger.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

ChangeOfVariable::ChangeOfVariable(const eckit::Configuration & conf) {
  const eckit::Configuration * config = &conf;
  ifs_change_of_variable_create_f90(self_, &config);
  Log::trace() << "ChangeOfVariable created" << std::endl;
}

// -----------------------------------------------------------------------------

ChangeOfVariable::~ChangeOfVariable() {
  Log::trace() << "ChangeOfVariable destructed" << std::endl;
}


// -----------------------------------------------------------------------------

void ChangeOfVariable::multiply(StateIFS & xx) const {
  ifs_change_of_variable_mult_f90(self_, xx.toFortran());
}

// -----------------------------------------------------------------------------

void ChangeOfVariable::multiply(IncrementIFS & dx) const {
  ifs_change_of_variable_mult_f90(self_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void ChangeOfVariable::inverseMultiply(IncrementIFS & dx) const {
  ifs_change_of_variable_invmult_f90(self_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void ChangeOfVariable::transposeInverseMultiply(IncrementIFS & dx) const {
  ifs_change_of_variable_invmult_ad_f90(self_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void ChangeOfVariable::print(std::ostream & os) const {
  os << "ChangeOfVariable::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
