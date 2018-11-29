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

public:
  HybridCovariance4D(const Geometry_ &, const Variables_ &,
      const eckit::Configuration &, const State4D_ &);
  ~HybridCovariance4D();

  void advectedLinearize(const State4D_ &, const Geometry_ &);
  void advectedMultiply(const Increment4D_ &, Increment4D_ &) const;
  void advectedInverseMultiply(const Increment4D_ &, Increment4D_ &) const;
  const ModelSpaceCovarianceBase<MODEL> & covar() const {return static_->covar();}

private:
  boost::scoped_ptr<ModelSpaceCovariance4DBase<MODEL> > static_;
  boost::scoped_ptr<ModelSpaceCovariance4DBase<MODEL> > ensemble_;
  double ensWeight_;
};

// =============================================================================

/// Constructor, destructor
// -----------------------------------------------------------------------------
template<typename MODEL>
HybridCovariance4D<MODEL>::HybridCovariance4D(const Geometry_ & resol,
    const Variables_ & vars, const eckit::Configuration & config,
    const State4D_ & xb) :
    ModelSpaceCovariance4DBase<MODEL>::ModelSpaceCovariance4DBase(resol,
        config), static_(
        Covariance4DFactory<MODEL>::create(
            eckit::LocalConfiguration(config, "static_covariance"), resol, vars, xb)), ensemble_(
        Covariance4DFactory<MODEL>::create(
            eckit::LocalConfiguration(config, "ensemble_covariance"), resol, vars, xb)) {
  ensWeight_ = config.getDouble("ensemble_weight");
  ASSERT(ensWeight_ > 0.0 && ensWeight_ <= 1.0);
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
  static_->multiply(dxi, dxo);
  dxo *= (1.0 - ensWeight_);
  Increment4D_ tmp(dxo);
  ensemble_->multiply(dxi, tmp);
  dxo.axpy(ensWeight_, tmp);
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
