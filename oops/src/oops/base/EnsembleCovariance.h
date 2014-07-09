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

#ifndef OOPS_BASE_ENSEMBLECOVARIANCE_H_
#define OOPS_BASE_ENSEMBLECOVARIANCE_H_

#include <boost/foreach.hpp>
#include <boost/ptr_container/ptr_vector.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/GMRESR.h"
#include "oops/base/Ensemble.h"
#include "oops/base/EnsemblesCollection.h"
#include "oops/base/IdentityMatrix.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"

namespace oops {

/// Generic ensemble based model space error covariance.

// -----------------------------------------------------------------------------
template <typename MODEL>
class EnsembleCovariance : public ModelSpaceCovarianceBase<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::LocalizationMatrix    Localization_;
  typedef typename MODEL::State                 State_;
  typedef Ensemble<MODEL>                       Ensemble_;
  typedef boost::shared_ptr<Ensemble<MODEL> >   EnsemblePtr_;
  typedef EnsemblesCollection<MODEL>            EnsemblesCollection_;

 public:
  EnsembleCovariance(const Geometry_ &, const util::Config &);
  ~EnsembleCovariance();

  void linearize(const State_ &, const Geometry_ &);

  void mult(const Increment_ &, Increment_ &) const;
  void inv_mult(const Increment_ &, Increment_ &) const;
  void multiply(const Increment_ & dxi, Increment_ & dxo) const {this->mult(dxi, dxo);}

  Increment_ * newIncrement() const;
  void randomize(Increment_ &) const;

 private:
  const util::Config config_;
  const util::DateTime time_;
  boost::scoped_ptr<Localization_> loc_;
};

// =============================================================================

/// Constructor, destructor
// -----------------------------------------------------------------------------
template<typename MODEL>
EnsembleCovariance<MODEL>::EnsembleCovariance(const Geometry_ &,
                                              const util::Config & config)
  : config_(config), time_(config_.getData("date")), loc_()
{
  LOG(Trace) << "EnsembleCovariance created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
EnsembleCovariance<MODEL>::~EnsembleCovariance() {
  LOG(Trace) << "EnsembleCovariance destructed.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance<MODEL>::linearize(const State_ & xb,
                                          const Geometry_ & resol) {
  // Compute the ensemble of perturbations at time of xb.
  ASSERT(xb.validTime() == time_);
  EnsemblePtr_ ens_k(new Ensemble_(xb.validTime(), config_));
  ens_k->linearize(xb, resol);
  EnsemblesCollection_::getInstance().put(xb.validTime(), ens_k);

  const util::Config conf(config_, "localization");
  loc_.reset(new Localization_(resol, conf));
  LOG(Trace) << "EnsembleCovariance linearized.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance<MODEL>::mult(const Increment_ & dxi,
                                     Increment_ & dxo) const {
  EnsemblePtr_ e_k2 = EnsemblesCollection_::getInstance()[dxi.validTime()];
  EnsemblePtr_ e_k1 = EnsemblesCollection_::getInstance()[dxo.validTime()];

  // Apply to dxi the block B_k1k2 of the B matrix which contains the
  // covariance of perturbations at time k1 with covariance at time k2
  dxo.zero();
  for (unsigned m = 0; m < e_k1->size(); ++m) {
    Increment_ dx(dxi);
    dx.schur_product_with((*e_k2)[m]);
    loc_->multiply(dx);
    dx.schur_product_with((*e_k1)[m]);

    // We can't use '+=' , dxo and dx aren't at the same time (QG)
    dxo.axpy(1.0, dx, false);
  }
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance<MODEL>::inv_mult(const Increment_ & dxi,
                                         Increment_ & dxo) const {
  IdentityMatrix<Increment_> Id;
  dxo.zero();
  GMRESR(dxo, dxi, *this, Id, 10, 1.0e-3);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance<MODEL>::randomize(Increment_ &) const {
  ABORT("EnsembleCovariance::randomize: Would it make sense?");
}
// -----------------------------------------------------------------------------
template<typename MODEL>
typename MODEL::Increment * EnsembleCovariance<MODEL>::newIncrement() const {
  return EnsemblesCollection_::getInstance()[time_]->newIncrement();
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_BASE_ENSEMBLECOVARIANCE_H_
