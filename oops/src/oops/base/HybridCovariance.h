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

#ifndef OOPS_BASE_HYBRIDCOVARIANCE_H_
#define OOPS_BASE_HYBRIDCOVARIANCE_H_

#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/GMRESR.h"
#include "oops/base/EnsembleCovariance.h"
#include "oops/base/IdentityMatrix.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"

namespace oops {

/// Generic hybrid static-ensemble model space error covariance.

// -----------------------------------------------------------------------------
template <typename MODEL>
class HybridCovariance : public ModelSpaceCovarianceBase<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::State                 State_;

 public:
  HybridCovariance(const Geometry_ &, const util::Config &);
  ~HybridCovariance();

  void linearize(const State_ &, const Geometry_ &);

  void mult(const Increment_ &, Increment_ &) const;
  void inv_mult(const Increment_ &, Increment_ &) const;
  void multiply(const Increment_ & dxi, Increment_ & dxo) const {this->mult(dxi, dxo);}

  Increment_ * newIncrement() const;
  void randomize(Increment_ &) const;

 private:
  boost::scoped_ptr< ModelSpaceCovarianceBase<MODEL> > static_;
  boost::scoped_ptr< EnsembleCovariance<MODEL> >  ensemble_;
  double ensWeight_;
};

// =============================================================================

/// Constructor, destructor
// -----------------------------------------------------------------------------
template<typename MODEL>
HybridCovariance<MODEL>::HybridCovariance(const Geometry_ & resol,
                                          const util::Config & config)
  : static_(CovarianceFactory<MODEL>::create(util::Config(config, "static"), resol))
{
  const util::Config ensConf(config, "ensemble");
  ensemble_.reset(new EnsembleCovariance<MODEL>(resol,  ensConf));

  ensWeight_ = config.getReal("ensemble_weight");
  ASSERT(ensWeight_ > 0.0 && ensWeight_ <= 1.0);
  LOG(Trace) << "HybridCovariance created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
HybridCovariance<MODEL>::~HybridCovariance() {
  LOG(Trace) << "HybridCovariance destructed";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance<MODEL>::linearize(const State_ & xb,
                                        const Geometry_ & resol) {
  static_->linearize(xb, resol);
  ensemble_->linearize(xb, resol);
  LOG(Trace) << "HybridCovariance linearized.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance<MODEL>::mult(const Increment_ & dxi,
                                   Increment_ & dxo) const {
  static_->mult(dxi, dxo);
  dxo *= (1.0-ensWeight_);
  Increment_ tmp(dxo);
  ensemble_->mult(dxi, tmp);
  dxo.axpy(ensWeight_, tmp);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance<MODEL>::inv_mult(const Increment_ & dxi,
                                       Increment_ & dxo) const {
  IdentityMatrix<Increment_> Id;
  dxo.zero();
  GMRESR(dxo, dxi, *this, Id, 10, 1.0e-3);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void HybridCovariance<MODEL>::randomize(Increment_ &) const {
  ABORT("HybridCovariance::randomize: Would it make sense?");
}
// -----------------------------------------------------------------------------
template<typename MODEL>
typename MODEL::Increment * HybridCovariance<MODEL>::newIncrement() const {
  return static_->newIncrement();
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_BASE_HYBRIDCOVARIANCE_H_
