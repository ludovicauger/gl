
#include "ifs/AllObsCovariance.h"

#include "ifs/AllObs.h"
#include "ifs/IfsFortran.h"
#include "ifs/IfsTraits.h"
#include "ifs/ObsVector.h"
#include "ifs/ObsSpaceODB.h"
#include "eckit/config/Configuration.h"
#include "util/Logger.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

AllObsCovariance::AllObsCovariance(const ObsSpaceODB & odb,
                                   const eckit::Configuration & conf) {
  const eckit::Configuration * config = &conf;
  ifs_r_setup_f90(&self_, odb.toFortran(), &config);
  Log::trace() << "AllObsCovariance created" << std::endl;
}

// -----------------------------------------------------------------------------

AllObsCovariance::~AllObsCovariance() {
  ifs_r_delete_f90(&self_);
  Log::trace() << "AllObsCovariance destructed" << std::endl;
}

// -----------------------------------------------------------------------------

void AllObsCovariance::linearize(const ObsVector & yobs) {
  ifs_r_linearize_f90(&self_, yobs.toFortran());
}

// -----------------------------------------------------------------------------

ObsVector * AllObsCovariance::multiply(const ObsVector & dy) const {
  ObsVector * dyout = new ObsVector(dy, false);
  ifs_r_mult_f90(&self_, dy.toFortran(), dyout->toFortran());
  return dyout;
}

// -----------------------------------------------------------------------------

ObsVector * AllObsCovariance::inverseMultiply(const ObsVector & dy) const {
  ObsVector * dyout = new ObsVector(dy, false);
  ifs_r_imul_f90(&self_, dy.toFortran(), dyout->toFortran());
  return dyout;
}

// -----------------------------------------------------------------------------

void AllObsCovariance::randomize(ObsVector & dy) const {
  ifs_r_randomize_f90(&self_, dy.toFortran());
}

// -----------------------------------------------------------------------------

double AllObsCovariance::getRMSE() const {
  double zz;
  ifs_r_rmse_f90(&self_, zz);
  return zz;
}

// -----------------------------------------------------------------------------

void AllObsCovariance::print(std::ostream & os) const {
  os << "AllObsCovariance::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
