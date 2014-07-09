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

#ifndef OOPS_BASE_MODELSPACECOVARIANCEBASE_H_
#define OOPS_BASE_MODELSPACECOVARIANCEBASE_H_

#include <boost/noncopyable.hpp>
#include <map>
#include <string>

#include "logger/Logger.h"
#include "util/Config.h"
#include "util/abor1_cpp.h"

namespace oops {

// -----------------------------------------------------------------------------

/* It could be better if ModelSpaceCovarianceBase inherited from the 
   ModelSpaceErrorBase in the MODEL definition and other formulations
   like the hybrid derive from that by over-writing what needs to
   be different (but not newIncrement for example).  YT */

/// Abstract base class for model space error covariances.
template <typename MODEL>
class ModelSpaceCovarianceBase {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::State                 State_;

 public:
  virtual ~ModelSpaceCovarianceBase() {}

  virtual void linearize(const State_ &, const Geometry_ &) =0;

  virtual void mult(const Increment_ &, Increment_ &) const =0;
  virtual void inv_mult(const Increment_ &, Increment_ &) const =0;

  virtual Increment_ * newIncrement() const =0;
  virtual void randomize(Increment_ &) const =0;
};

// -----------------------------------------------------------------------------

/// Covariance Factory
template <typename MODEL>
class CovarianceFactory {
  typedef typename MODEL::Geometry              Geometry_;
 public:
  static ModelSpaceCovarianceBase<MODEL> * create(const util::Config &,
                                                  const Geometry_ &);
  virtual ~CovarianceFactory() { makers_.clear(); }
 protected:
  explicit CovarianceFactory(const std::string &);
 private:
  virtual ModelSpaceCovarianceBase<MODEL> * make(const util::Config &,
                                                 const Geometry_ &) =0;
  static std::map < std::string, CovarianceFactory<MODEL> * > makers_;
};

// -----------------------------------------------------------------------------

template<class MODEL, class COVAR>
class CovarMaker : public CovarianceFactory<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  virtual ModelSpaceCovarianceBase<MODEL> * make(const util::Config & conf,
                                                 const Geometry_ & resol) {
    return new COVAR(resol, conf);
  }
 public:
  explicit CovarMaker(const std::string & name) : CovarianceFactory<MODEL>(name) {}
};

// =============================================================================

template <typename MODEL>
std::map < std::string, CovarianceFactory<MODEL> * > CovarianceFactory<MODEL>::makers_;

// -----------------------------------------------------------------------------

template <typename MODEL>
CovarianceFactory<MODEL>::CovarianceFactory(const std::string & name) {
  if (makers_.find(name) != makers_.end()) {
    LOG(Error) << name << " already registered in covariance factory.";
    ABORT("Element already registered in CovarianceFactory.");
  }
  makers_[name] = this;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
ModelSpaceCovarianceBase<MODEL>* CovarianceFactory<MODEL>::create(
                                                         const util::Config & conf,
                                                         const Geometry_ & resol) {
  const std::string id = conf.getData("covariance");
  LOG(Trace) << "ModelSpaceCovarianceBase type = " << id;
  typename std::map<std::string, CovarianceFactory<MODEL>*>::iterator
    j = makers_.find(id);
  if (j == makers_.end()) {
    LOG(Error) << id << " does not exist in covariance factory.";
    ABORT("Element does not exist in CovarianceFactory.");
  }
  return (*j).second->make(conf, resol);
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_MODELSPACECOVARIANCEBASE_H_
