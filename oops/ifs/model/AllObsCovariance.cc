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

#include "model/AllObsCovariance.h"

#include "model/AllObs.h"
#include "model/IfsFortran.h"
#include "model/ObsVector.h"
#include "util/Config.h"
#include "logger/Logger.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

AllObsCovariance::AllObsCovariance(const AllObs &,
                                   const util::Config & covarConfig) {
  const util::Config * configc = &covarConfig;
  ifs_r_setup_f90(&self_, &configc);
  LOG(Trace) << "AllObsCovariance created";
}

// -----------------------------------------------------------------------------

AllObsCovariance::~AllObsCovariance() {
  ifs_r_delete_f90(&self_);
  LOG(Trace) << "AllObsCovariance destructed";
}

// -----------------------------------------------------------------------------

void AllObsCovariance::linearize(const ObsVector & yobs) {
  ifs_r_linearize_f90(&self_, yobs.toFortran());
}

// -----------------------------------------------------------------------------

ObsVector * AllObsCovariance::mult(const ObsVector & dy) const {
  ObsVector * dyout = new ObsVector(dy, false);
  ifs_r_mult_f90(&self_, dy.toFortran(), dyout->toFortran());
  return dyout;
}

// -----------------------------------------------------------------------------

ObsVector * AllObsCovariance::inv_mult(const ObsVector & dy) const {
  ObsVector * dyout = new ObsVector(dy, false);
  ifs_r_imul_f90(&self_, dy.toFortran(), dyout->toFortran());
  return dyout;
}

// -----------------------------------------------------------------------------

double AllObsCovariance::getMeanError() const {
  double zz;
  ifs_r_mean_f90(&self_, zz);
  return zz;
}

// -----------------------------------------------------------------------------

void AllObsCovariance::randomize(ObsVector & dy) const {
  ifs_r_randomize_f90(&self_, dy.toFortran());
}

// -----------------------------------------------------------------------------

}  // namespace ifs
