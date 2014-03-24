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

#ifndef IFS_MODEL_ALLOBSCOVARIANCE_H_
#define IFS_MODEL_ALLOBSCOVARIANCE_H_

#include "model/IfsFortran.h"
#include "model/IfsTraits.h"
#include "oops/base/ObsErrorBase.h"
#include "util/ObjectCounter.h"

namespace util {
  class Config;
}

namespace ifs {
  class AllObs;
  class ObsVector;

// -----------------------------------------------------------------------------
/// Observation error covariance matrix for all IFS observations.

class AllObsCovariance : public oops::ObsErrorBase<IfsTraits>,
                         private util::ObjectCounter<AllObsCovariance> {
 public:
  static const std::string classname() {return "ifs::AllObsCovariance";}

  AllObsCovariance(const AllObs &, const util::Config &);
  ~AllObsCovariance();

/// Linearize and reset for inner loop
  void linearize(const ObsVector &);

/// Multiply a Departure by \f$R\f$
  ObsVector * mult(const ObsVector &) const;

/// Multiply a Departure by \f$R^{-1}\f$
  ObsVector * inv_mult(const ObsVector &) const;

/// Get mean error for Jo table
  double getMeanError() const;

/// Generate random perturbation
  void randomize(ObsVector &) const;

 private:
  F90rmat * self_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODEL_ALLOBSCOVARIANCE_H_
