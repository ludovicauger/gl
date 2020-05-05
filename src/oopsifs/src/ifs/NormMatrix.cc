
#include "ifs/NormMatrix.h"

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

NormMatrix::NormMatrix(const eckit::Configuration & conf) {
  const eckit::Configuration * config = &conf;
  ifs_norm_matrix_create_f90(self_, &config);
  Log::trace() << "NormMatrix created" << std::endl;
}

// -----------------------------------------------------------------------------

NormMatrix::~NormMatrix() {
  Log::trace() << "ChangeOfVariable destructed" << std::endl;
}


// -----------------------------------------------------------------------------

void NormMatrix::multiply(StateIFS & xx) const {
  ifs_norm_matrix_mult_f90(self_, xx.toFortran());
}

// -----------------------------------------------------------------------------

void NormMatrix::multiply(IncrementIFS & dx) const {
  ifs_norm_matrix_mult_f90(self_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void NormMatrix::print(std::ostream & os) const {
  os << "NormMatrix::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
