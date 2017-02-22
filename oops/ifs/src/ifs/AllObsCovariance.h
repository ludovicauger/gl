#ifndef IFS_ALLOBSCOVARIANCE_H_
#define IFS_ALLOBSCOVARIANCE_H_

#include "ifs/IfsFortran.h"
#include "ifs/IfsTraits.h"
#include "oops/interface/ObsErrorBase.h"
#include "util/ObjectCounter.h"

namespace eckit {
  class Configuration;
}

namespace ifs {

// -----------------------------------------------------------------------------
/// Observation error covariance matrix for all IFS observations.

class AllObsCovariance : public oops::ObsErrorBase<IfsTraits>,
                         private util::ObjectCounter<AllObsCovariance> {

 public:
  static const std::string classname() {return "ifs::AllObsCovariance";}

  AllObsCovariance(const ObsSpaceODB &, const eckit::Configuration &);
  ~AllObsCovariance();

/// Linearize and reset for inner loop
  void linearize(const ObsVector &);

/// Multiply a Departure by \f$R\f$
  ObsVector * multiply(const ObsVector &) const;

/// Multiply a Departure by \f$R^{-1}\f$
  ObsVector * inverseMultiply(const ObsVector &) const;

/// Generate random perturbation
  void randomize(ObsVector &) const;

/// Get mean error for Jo table
  double getRMSE() const;

 private:
  void print(std::ostream &) const;

  F90rmat * self_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_ALLOBSCOVARIANCE_H_
