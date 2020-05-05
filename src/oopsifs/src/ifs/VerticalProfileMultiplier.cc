
#include "ifs/VerticalProfileMultiplier.h"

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

VerticalProfileMultiplier::VerticalProfileMultiplier(const eckit::Configuration & conf) {
  const eckit::Configuration * config = &conf;
  ifs_vertical_profile_create_f90(self_, &config);
  Log::trace() << "VerticalProfileMultiplier created" << std::endl;
}

// -----------------------------------------------------------------------------

VerticalProfileMultiplier::~VerticalProfileMultiplier() {
  Log::trace() << "VerticalProfileMultiplier destructed" << std::endl;
}


// -----------------------------------------------------------------------------

void VerticalProfileMultiplier::multiply(StateIFS & xx) const {
  ifs_vertical_profile_mult_f90(self_, xx.toFortran());
}

// -----------------------------------------------------------------------------

void VerticalProfileMultiplier::multiply(IncrementIFS & dx) const {
  ifs_vertical_profile_mult_f90(self_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void VerticalProfileMultiplier::inverseMultiply(IncrementIFS & dx) const {
}

// -----------------------------------------------------------------------------

void VerticalProfileMultiplier::transposeInverseMultiply(IncrementIFS & dx) const {
}

// -----------------------------------------------------------------------------

void VerticalProfileMultiplier::print(std::ostream & os) const {
  os << "VerticalProfileMultiplier::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
