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

#ifndef OOPS_BASE_MODELSPACECOVARIANCE4DBASE_H_
#define OOPS_BASE_MODELSPACECOVARIANCE4DBASE_H_

#include <boost/noncopyable.hpp>
#include <map>
#include <string>

#include "util/Logger.h"
#include "oops/interface/Geometry.h"
#include "oops/assimilation/Increment4D.h"
#include "oops/assimilation/State4D.h"
#include "oops/interface/Variables.h"
#include "eckit/config/Configuration.h"
#include "util/abor1_cpp.h"
#include "oops/base/Advector.h"
#include "oops/base/Ensemble.h"
#include "oops/base/EnsemblesCollection.h"
#include "eckit/config/LocalConfiguration.h"

namespace util {
class DateTime;
}

extern "C" {
void ifs_dr_hook_f90(char*, const int &);
}

namespace oops {

template<typename MODEL>
class ModelSpaceCovariance4DAdvector {
  typedef State4D<MODEL> State4D_;
  typedef Increment4D<MODEL> Increment4D_;
  typedef Advector<MODEL> Advector_;
  typedef Ensemble<MODEL> Ensemble_;
  typedef boost::shared_ptr<Ensemble<MODEL> > EnsemblePtr_;
  typedef EnsemblesCollection<MODEL> EnsemblesCollection_;

public:

  ModelSpaceCovariance4DAdvector(const eckit::LocalConfiguration & config) :
      config_(config) {

    advector_.reset(new boost::ptr_vector<Advector_>());
    advector_inv_.reset(new boost::ptr_vector<Advector_>());
    advector_ad_.reset(new boost::ptr_vector<Advector_>());
  }

  void linearize(const State4D_ & xb) {

    ifs_dr_hook_f90("ADVECTOR_BUILD", 0);
    if (config_.has("advection")) {
      Log::info() << "ModelSpaceCovariance4DAdvector is build with Advector";
      const eckit::LocalConfiguration cfg(config_, "advection");
      param_adv_.reset(new eckit::LocalConfiguration(cfg, "fields_to_be_interpolated"));

      for (unsigned k = 1; k < xb.statesNumber(); ++k) {
        time_.push_back(new util::DateTime(xb[k].validTime()));
        advector_->push_back(
            new Advector_(xb[k], cfg, false));
        advector_inv_->push_back(
            new Advector_(xb[k], cfg, false));
        advector_ad_->push_back(
            new Advector_(xb[k], cfg, true));

        (*advector_)[k - 1].set_wind(xb);
        (*advector_inv_)[k - 1].set_wind_inv(xb);
        (*advector_ad_)[k - 1] = (*advector_)[k - 1];
      }
    }
    ifs_dr_hook_f90("ADVECTOR_BUILD", 1);
  }

  void mult(const Increment4D_ & dxi, Increment4D_ & dxo) const {
    for (unsigned k = 0; k < advector_->size(); ++k) {
      (*advector_)[k].advect(dxi[k + 1], *param_adv_, dxo[k + 1]);
    }
  }

  void mult_ad(const Increment4D_ & dxi, Increment4D_ & dxo) const {
    for (unsigned k = 0; k < advector_ad_->size(); ++k) {
      (*advector_ad_)[k].advect(dxi[k + 1], *param_adv_, dxo[k + 1]);
    }
  }

  void inv_mult_ensemble() const {
    for (unsigned k = 0; k < advector_inv_->size(); ++k) {
      if (EnsemblesCollection_::getInstance().has(time_[k])) {
        Log::info()
            << "ModelSpaceCovariance4DAdvector inv_mult_ensemble() called for date = "
            << time_[k];
        EnsemblePtr_ ens = EnsemblesCollection_::getInstance()[time_[k]];
        for (unsigned l = 0; l < ens->size(); ++l) {
          (*advector_inv_)[k].advect((*ens)[l], *param_adv_, (*ens)[l]);
        }
      }
    }
  }



private:
  const eckit::LocalConfiguration config_;
  boost::ptr_vector<util::DateTime> time_;
  boost::scoped_ptr<boost::ptr_vector<Advector_> > advector_;
  boost::scoped_ptr<boost::ptr_vector<Advector_> > advector_ad_;
  boost::scoped_ptr<boost::ptr_vector<Advector_> > advector_inv_;
  boost::scoped_ptr<eckit::LocalConfiguration> param_adv_;
};

// -----------------------------------------------------------------------------

// Should this be one with the ErrorCovariance class in the interface directory? YT

/// Abstract base class for model space error covariances.
template<typename MODEL>
class ModelSpaceCovariance4DBase {
  typedef Geometry<MODEL> Geometry_;
  typedef State4D<MODEL> State4D_;
  typedef Increment4D<MODEL> Increment4D_;
  typedef Variables<MODEL> Variables_;
  typedef ModelSpaceCovariance4DAdvector<MODEL> Advector_;

public:

  ModelSpaceCovariance4DBase(const Geometry_ &,
      const eckit::LocalConfiguration & config) :
      adv_(config) {
  }

  virtual ~ModelSpaceCovariance4DBase() {
  }

  void linearize(const State4D_ & xb, const Geometry_ & resol) {
    adv_.linearize(xb);
    advectedLinearize(xb, resol);
    adv_.inv_mult_ensemble();
  }

  virtual void multiply(const Increment4D_ & dxi, Increment4D_ & dxo) const {
    Increment4D_ dxadv(dxi);
    adv_.mult_ad(dxi, dxadv);
    advectedMultiply(dxadv, dxo);
    adv_.mult(dxo, dxo);
  }

  void inverseMultiply(const Increment4D_ &, Increment4D_ &) const {
  }

  virtual void randomize(Increment4D_ &) const {
  }

  virtual void advectedLinearize(const State4D_ &, const Geometry_ &) = 0;
  virtual void advectedMultiply(const Increment4D_ &, Increment4D_ &) const = 0;
  virtual void advectedInverseMultiply(const Increment4D_ &,
      Increment4D_ &) const = 0;
  virtual const ModelSpaceCovarianceBase<MODEL> & covar() const = 0;

protected:
  Advector_ adv_;
};

// -----------------------------------------------------------------------------

/// Covariance Factory
template<typename MODEL>
class Covariance4DFactory {
  typedef Geometry<MODEL> Geometry_;
  typedef Variables<MODEL> Variables_;
  typedef State4D<MODEL> State4D_;

public:
  static ModelSpaceCovariance4DBase<MODEL> * create(
      const eckit::Configuration &, const Geometry_ &, const Variables_ &,
      const State4D_ &);
  virtual ~Covariance4DFactory() {
    makers_.clear();
  }
protected:
  explicit Covariance4DFactory(const std::string &);
private:
  virtual ModelSpaceCovariance4DBase<MODEL> * make(const eckit::Configuration &,
      const Geometry_ &, const Variables_ &, const State4D_ &) =0;
  static std::map<std::string, Covariance4DFactory<MODEL> *> makers_;
};

// -----------------------------------------------------------------------------

template<class MODEL, class COVAR>
class Covar4DMaker: public Covariance4DFactory<MODEL> {
  typedef Geometry<MODEL> Geometry_;
  typedef Variables<MODEL> Variables_;
  typedef State4D<MODEL> State4D_;

  virtual ModelSpaceCovariance4DBase<MODEL> * make(
      const eckit::Configuration & conf, const Geometry_ & resol,
      const Variables_ & vars, const State4D_ & xb) {
    return new COVAR(resol, vars, conf, xb);
  }
public:
  explicit Covar4DMaker(const std::string & name) :
      Covariance4DFactory<MODEL>(name) {
  }
};

// =============================================================================

template<typename MODEL>
std::map<std::string, Covariance4DFactory<MODEL> *> Covariance4DFactory<MODEL>::makers_;

// -----------------------------------------------------------------------------

template<typename MODEL>
Covariance4DFactory<MODEL>::Covariance4DFactory(const std::string & name) {
  if (makers_.find(name) != makers_.end()) {
    Log::error() << name << " already registered in covariance factory.";
    ABORT("Element already registered in Covariance4DFactory.");
  }
  makers_[name] = this;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ModelSpaceCovariance4DBase<MODEL>* Covariance4DFactory<MODEL>::create(
    const eckit::Configuration & conf, const Geometry_ & resol,
    const Variables_ & vars, const State4D_ & xb) {
  const std::string id = conf.getString("covariance");
  Log::trace() << "ModelSpaceCovariance4DBase type = " << id;
  typename std::map<std::string, Covariance4DFactory<MODEL>*>::iterator j =
      makers_.find(id);
  if (j == makers_.end()) {
    Log::error() << id << " does not exist in covariance factory.";
    Log::error() << "Covariance factory contains " << makers_.size()
        << " elements:";
    for (typename std::map<std::string, Covariance4DFactory<MODEL>*>::const_iterator jj =
        makers_.begin(); jj != makers_.end(); ++jj) {
      Log::error() << "A" << jj->first << "B";
    }
    ABORT("Element does not exist in Covariance4DFactory.");
  }
  return (*j).second->make(conf, resol, vars, xb);
}

// -----------------------------------------------------------------------------

}// namespace oops

#endif  // OOPS_BASE_MODELSPACECOVARIANCE4DBASE_H_
