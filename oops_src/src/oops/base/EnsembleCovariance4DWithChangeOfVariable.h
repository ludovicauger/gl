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

#ifndef OOPS_BASE_ENSEMBLECOVARIANCE4DWITHCHANGEOFVARIABLE_H_
#define OOPS_BASE_ENSEMBLECOVARIANCE4DWITHCHANGEOFVARIABLE_H_

#include <boost/ptr_container/ptr_vector.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"
#include "oops/interface/Geometry.h"
#include "oops/interface/Localization.h"
#include "oops/interface/GenericMatrix.h"
#include "oops/base/ModelSpaceCovariance4DBase.h"
#include "oops/base/Ensemble.h"
#include "oops/base/EnsemblesCollection.h"
#include "util/DateTime.h"

namespace oops {

// The 4D Ensemble Covariance is connected to the Ensemble identified by id. It contains
// a Localization object and a ChangeOfVariable object.

// -----------------------------------------------------------------------------
template<typename MODEL>
class EnsembleCovariance4DWithChangeOfVariable: public ModelSpaceCovariance4DBase<
    MODEL> {
  typedef Geometry<MODEL> Geometry_;
  typedef Variables<MODEL> Variables_;
  typedef Increment<MODEL> Increment_;
  typedef State4D<MODEL> State4D_;
  typedef Increment4D<MODEL> Increment4D_;
  typedef Ensemble<MODEL> Ensemble_;
  typedef Localization<MODEL> Localization_;
  typedef boost::shared_ptr<Ensemble<MODEL> > EnsemblePtr_;
  typedef EnsemblesCollection<MODEL> EnsemblesCollection_;
  typedef std::pair<util::DateTime, int> Key_;
  typedef GenericMatrix<MODEL> GenericMatrix_;
  typedef GenericMatrixFactory<MODEL> MatrixFactory_;

public:
  EnsembleCovariance4DWithChangeOfVariable(const Geometry_ &,
      const Variables_ &, const eckit::Configuration &, const State4D_ &);
  void advectedLinearize(const State4D_ &, const Geometry_ &);
  void advectedMultiply(const Increment4D_ &, Increment4D_ &) const;
  void advectedInverseMultiply(const Increment4D_ &, Increment4D_ &) const;
  const ModelSpaceCovarianceBase<MODEL> & covar() const {
    return *static_;
  }

private:
  void schur_add(const Increment_ &, const Increment_ & dxi, Increment_ & dxo,
      Increment_ & tmp) const;
  void assign_no_date_ctrl(const Increment_ &, Increment_ &) const;
  void toControlVariableTimes(const Increment4D_ &, Increment4D_ &) const;
  void toControlVariableTimes_ad(const Increment4D_ &, Increment4D_ &) const;
  unsigned ntslots() const {
    return time_.size();
  }

  const eckit::LocalConfiguration config_;
  boost::scoped_ptr<ModelSpaceCovarianceBase<MODEL> > static_;
  boost::scoped_ptr<Localization_> loc_;
  boost::ptr_vector<util::DateTime> time_;
  boost::scoped_ptr<GenericMatrix_> change_of_variable_;
  bool adaptControleVariableTimes;
  int id_;
};

// =============================================================================

// -----------------------------------------------------------------------------
template<typename MODEL>
EnsembleCovariance4DWithChangeOfVariable<MODEL>::EnsembleCovariance4DWithChangeOfVariable(
    const Geometry_ & resol, const Variables_ &,
    const eckit::Configuration & config, const State4D_ &) :
    ModelSpaceCovariance4DBase<MODEL>::ModelSpaceCovariance4DBase(resol,
        config), config_(config), loc_(0), static_(0), change_of_variable_(0), adaptControleVariableTimes(
        false) {

  id_ = 0;
  if (config.has("id"))
    id_ = config.getInt("id");
  change_of_variable_.reset(
      MatrixFactory_::create(eckit::LocalConfiguration(config, "change_of_variable")));

  Log::trace() << "EnsembleCovariance4DWithChangeOfVariable created.";
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::advectedLinearize(
    const State4D_ & xb, const Geometry_ & resol) {
  unsigned nbtslots;
  std::vector < eckit::LocalConfiguration > confEnsemble;
  config_.get("ensemble", confEnsemble);
  nbtslots = confEnsemble.size();

  /*
   * Build localization
   */
  const eckit::LocalConfiguration conf(config_, "localization");
  loc_.reset(new Localization_(resol, conf));

  /*
   * Build ensemble
   */
  time_.clear();
  for (unsigned jsub = 0; jsub < nbtslots; ++jsub) {
    util::DateTime* dt = new util::DateTime(
        confEnsemble[jsub].getString("reference_time"));
    Key_ id = std::make_pair(*dt, id_);

    EnsemblePtr_ ens_k(new Ensemble_(*dt, confEnsemble[jsub]));
    ens_k->build(xb[jsub], resol);
    EnsemblesCollection_::getInstance().put(id, ens_k);
    time_.push_back(dt);
  }

  /*
   * Read files
   */
  for (unsigned jsub = 0; jsub < ntslots(); ++jsub) {
    Key_ id = std::make_pair(time_[jsub], id_);
    EnsemblePtr_ ens = EnsemblesCollection_::getInstance()[id];
    ens->read();
  }

  for (unsigned jsub = 0; jsub < ntslots(); ++jsub) {
    Key_ id = std::make_pair(time_[jsub], id_);
    EnsemblePtr_ ens = EnsemblesCollection_::getInstance()[id];
    for (unsigned l = 0; l < ens->size(); ++l) {
      change_of_variable_->multiply((*ens)[l]);
    }
  }

  /*
   * Calculate mean
   */
  int nb_sub_ens;
  for (unsigned jsub = 0; jsub < ntslots(); ++jsub) {
    Key_ id = std::make_pair(time_[jsub], id_);
    nb_sub_ens = confEnsemble[jsub].getInt("sub_ens");
    EnsemblePtr_ ens = EnsemblesCollection_::getInstance()[id];
    ens->to_perturbations(nb_sub_ens);
  }

  // Check times
  if (ntslots() == xb.statesNumber()) {
    Log::info()
        << "EnsembleCovariance4DWithChangeOfVariable: Same times in ControleVariable and Ensemble";
  } else if ((2 * ntslots() - 1) == xb.statesNumber()) {
    adaptControleVariableTimes = true;
    if (ntslots() < 3) {
      ABORT(
          "EnsembleCovariance4DWithChangeOfVariable: Number of times in Ensemble too small, quit !!");
    } else {
      Log::info()
          << "EnsembleCovariance4DWithChangeOfVariable: Different times in ControleVariable and Ensemble, but can deal with it";
    }
  } else {
    ABORT(
        "EnsembleCovariance4DWithChangeOfVariable: Different times in ControleVariable and Ensemble, quit !!");
  }

  Log::trace() << "EnsembleCovariance4DWithChangeOfVariable linearized.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::advectedMultiply(
    const Increment4D_ & dxi, Increment4D_ & dxo) const {
  dxo.zero();
  Increment_ dx_loc(dxo[0]);
  Increment4D_ dxi_tmp(dxi);
  Increment4D_ dxo_tmp(dxo);
  Increment_ tmp(dxo[0]);
  Key_ id0 = std::make_pair(time_[0], id_);
  EnsemblePtr_ e = EnsemblesCollection_::getInstance()[id0];
  unsigned ensSize = e->size();

  /*
   * Change variable in dxi
   */
  toControlVariableTimes_ad(dxi, dxi_tmp);
  for (unsigned k = 0; k < ntslots(); ++k) {
    change_of_variable_->transposeInverseMultiply(dxi_tmp[k]);
  }

  for (unsigned l = 0; l < e->size(); ++l) {
    dx_loc.zero();
    for (unsigned k2 = 0; k2 < ntslots(); ++k2) {
      Key_ idk2 = std::make_pair(time_[k2], id_);
      EnsemblePtr_ e_k2 = EnsemblesCollection_::getInstance()[idk2];
      schur_add((*e_k2)[l], dxi_tmp[k2], dx_loc, tmp);
    }

    loc_->multiply(dx_loc);

    for (unsigned k1 = 0; k1 < ntslots(); ++k1) {
      Key_ idk1 = std::make_pair(time_[k1], id_);
      EnsemblePtr_ e_k1 = EnsemblesCollection_::getInstance()[idk1];
      schur_add((*e_k1)[l], dx_loc, dxo_tmp[k1], tmp);
    }

    /*
     * Version without any localization ... for testing and debugging
     *
     dxo.zero();
     for (unsigned l = 0; l < e->size(); ++l) {
     for (unsigned k1 = 0; k1 < ntslots(); ++k1) {
     EnsemblePtr_ e_k1 =
     EnsemblesCollection_::getInstance()[dxi[k1].validTime()];
     for (unsigned k2 = 0; k2 < ntslots(); ++k2) {
     EnsemblePtr_ e_k2 =
     EnsemblesCollection_::getInstance()[dxi[k2].validTime()];
     double zz = (*e_k2)[l].dot_product_with(dxi[k2]);
     dxo[k1].axpy(zz, (*e_k1)[l]);
     }
     }*/
  }

  /*
   * Go back to the right variables
   */
  for (unsigned k = 0; k < ntslots(); ++k) {
    change_of_variable_->inverseMultiply(dxo_tmp[k]);
  }
  toControlVariableTimes(dxo_tmp, dxo);
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::schur_add(const Increment_ & pert,
    const Increment_ & dxi, Increment_ & dxo, Increment_ & tmp_schur) const {
  tmp_schur = pert;
  tmp_schur.schur_product_with(dxi);
  dxo.axpy(1.0, tmp_schur, false);
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::advectedInverseMultiply(
    const Increment4D_ & dxi, Increment4D_ & dxo) const {
  dxo.zero();
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::toControlVariableTimes(
    const Increment4D_ & dxi, Increment4D_ & dxo) const {
  if (adaptControleVariableTimes) {
    assign_no_date_ctrl(dxi[0], dxo[0]); //dxo[0] = dxi[0];

    for (unsigned k = 1; k < ntslots(); ++k) {
      assign_no_date_ctrl(dxi[k - 1], dxo[2 * k - 1]); //dxo[2 * k - 1] = dxi[k - 1];
      dxo[2 * k - 1] *= 0.5;
      dxo[2 * k - 1].axpy(0.5, dxi[k], false);

      assign_no_date_ctrl(dxi[k], dxo[2 * k]); //dxo[2 * k] = dxi[k];
    }
  } else {
    dxo = dxi;
  }
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::toControlVariableTimes_ad(
    const Increment4D_ & dxi, Increment4D_ & dxo) const {
  if (adaptControleVariableTimes) {
    unsigned nb = ntslots();

    assign_no_date_ctrl(dxi[0], dxo[0]); //dxo[0] = dxi[0];
    dxo[0].axpy(0.5, dxi[1], false);

    for (unsigned k = 1; k < (nb - 1); ++k) {
      assign_no_date_ctrl(dxi[2 * k], dxo[k]); //dxo[k] = dxi[2 * k];
      dxo[k].axpy(0.5, dxi[2 * k - 1], false);
      dxo[k].axpy(0.5, dxi[2 * k + 1], false);
    }

    assign_no_date_ctrl(dxi[2 * nb - 2], dxo[nb - 1]); //dxo[nb - 1] = dxi[2 * nb - 2];
    dxo[nb - 1].axpy(0.5, dxi[2 * nb - 3], false);

  } else {
    dxo = dxi;
  }
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void EnsembleCovariance4DWithChangeOfVariable<MODEL>::assign_no_date_ctrl(
    const Increment_ & dxi, Increment_ & dxo) const {
  dxo.zero();
  dxo.axpy(1.0, dxi, false);
}

// -----------------------------------------------------------------------------
}// namespace oops

#endif  // OOPS_BASE_ENSEMBLECOVARIANCE4DWITHCHANGEOFVARIABLE_H_
