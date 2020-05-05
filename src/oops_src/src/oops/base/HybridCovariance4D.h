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

#ifndef OOPS_BASE_HYBRIDCOVARIANCE4D_H_
#define OOPS_BASE_HYBRIDCOVARIANCE4D_H_

#include <boost/scoped_ptr.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"
#include "oops/base/ModelSpaceCovariance4DBase.h"
#include "oops/interface/Geometry.h"
#include "oops/interface/Variables.h"
#include "oops/interface/GenericMatrix.h"
#include "util/DateTime.h"
#include "util/abor1_cpp.h"

namespace oops {

/// Generic hybrid static-ensemble model space error covariance.

// -----------------------------------------------------------------------------
template<typename MODEL>
class HybridCovariance4D: public ModelSpaceCovariance4DBase<MODEL> {
  typedef Geometry<MODEL> Geometry_;
  typedef State4D<MODEL> State4D_;
  typedef Increment4D<MODEL> Increment4D_;
  typedef Variables<MODEL> Variables_;
  typedef GenericMatrix<MODEL> GenericMatrix_;
  typedef GenericMatrixFactory<MODEL> MatrixFactory_;

public:
  HybridCovariance4D(const Geometry_ &, const Variables_ &,
      const eckit::Configuration &, const State4D_ &);
  ~HybridCovariance4D();

  void advectedLinearize(const State4D_ &, const Geometry_ &);
  void advectedMultiply(const Increment4D_ &, Increment4D_ &) const;
  void advectedInverseMultiply(const Increment4D_ &, Increment4D_ &) const;
  const ModelSpaceCovarianceBase<MODEL> & covar() const {
    return static_->covar();
  }

private:
  boost::scoped_ptr<ModelSpaceCovariance4DBase<MODEL> > static_;
  boost::scoped_ptr<ModelSpaceCovariance4DBase<MODEL> > ensemble_;
  boost::scoped_ptr<GenericMatrix_> ensemble_weight_;
  boost::scoped_ptr<GenericMatrix_> static_weight_;

};

// =============================================================================

/// Constructor, destructor
// -----------------------------------------------------------------------------
template<typename MODEL>
HybridCovariance4D<MODEL>::HybridCovariance4D(
    const Geometry_ & resol, const Variables_ & vars,
    const eckit::Configuration & config, const State4D_ & xb) :
    ensemble_weight_(
        MatrixFactory_::create(
            eckit::LocalConfiguration(config, "ensemble_weight"))), static_weight_(
        MatrixFactory_::create(
            eckit::LocalConfiguration(config, "static_weight"))),
        ModelSpaceCovariance4DBase<MODEL>::ModelSpaceCovariance4DBase(resol, config), static_(
        Covariance4DFactory <MODEL> ::create(eckit::LocalConfiguration(config, "static_covariance"),
                resol, vars, xb)), ensemble_(
        Covariance4DFactory <MODEL> ::create(eckit::LocalConfiguration(config, "ensemble_covariance"),
                resol, vars, xb)) {
  Log::trace() << "HybridCovariance4D created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
HybridCovariance4D<MODEL>::~HybridCovariance4D() {
  Log::trace() << "HybridCovariance4D destructed";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance4D<MODEL>::advectedLinearize(const State4D_ & xb,
    const Geometry_ & resol) {
  static_->linearize(xb, resol);
  ensemble_->linearize(xb, resol);
  Log::trace() << "HybridCovariance4D linearized.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance4D<MODEL>::advectedMultiply(const Increment4D_ & dxi,
    Increment4D_ & dxo) const {
  Increment4D_ tmp(dxo);
  Increment4D_ dxistat(dxi);
  static_weight_->multiply(dxistat);
  static_->multiply(dxistat, dxo);
  static_weight_->multiply(dxo);

  Increment4D_ dxiens(dxi);
  ensemble_weight_->multiply(dxiens);
  ensemble_->multiply(dxiens, tmp);
  ensemble_weight_->multiply(tmp);

  dxo += tmp;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance4D<MODEL>::advectedInverseMultiply(
    const Increment4D_ & dxi, Increment4D_ & dxo) const {
  dxo.zero();
}

// -----------------------------------------------------------------------------
}// namespace oops

#endif  // OOPS_BASE_HYBRIDCOVARIANCE4D_H_
