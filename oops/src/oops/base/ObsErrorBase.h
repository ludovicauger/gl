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

#ifndef OOPS_BASE_OBSERRORBASE_H_
#define OOPS_BASE_OBSERRORBASE_H_

#include <boost/noncopyable.hpp>
#include <map>
#include <string>

#include "logger/Logger.h"
#include "util/Config.h"
#include "util/abor1_cpp.h"

namespace oops {

// -----------------------------------------------------------------------------
/// Base class for observation error covariance matrices.
/*!
 * Base class for observation error covariance matrices for a given
 * observation type.
 */

template<typename MODEL>
class ObsErrorBase : private boost::noncopyable {
  typedef typename MODEL::ObsVector             ObsVector_;

 public:
  virtual ~ObsErrorBase() {}

/// Linearize and reset for inner loop if needed
  virtual void linearize(const ObsVector_ &) =0;

/// Multiply a Departure by \f$R\f$
  virtual ObsVector_ * mult(const ObsVector_ &) const =0;

/// Multiply a Departure by \f$R^{-1}\f$
  virtual ObsVector_ * inv_mult(const ObsVector_ &) const =0;

/// Get mean error for Jo table
  virtual double getMeanError() const =0;

/// Generate random perturbation
  virtual void randomize(ObsVector_ &) const =0;
};

// -----------------------------------------------------------------------------

/// ObsErrorFactory Factory
template <typename MODEL>
class ObsErrorFactory {
  typedef typename MODEL::ObsOperator           ObsOperator_;
 public:
  static ObsErrorBase<MODEL> * create(const ObsOperator_ &, const util::Config &);
  virtual ~ObsErrorFactory() { getMakers().clear(); }
 protected:
  explicit ObsErrorFactory(const std::string &);
 private:
  virtual ObsErrorBase<MODEL> * make(const ObsOperator_ &, const util::Config &) =0;
  static std::map < std::string, ObsErrorFactory<MODEL> * > & getMakers() {
    static std::map < std::string, ObsErrorFactory<MODEL> * > makers_;
    return makers_;
  }
};

// -----------------------------------------------------------------------------

template<class MODEL, class T>
class ObsErrorMaker : public ObsErrorFactory<MODEL> {
  typedef typename MODEL::ObsOperator           ObsOperator_;
  virtual ObsErrorBase<MODEL> * make(const ObsOperator_ & obs, const util::Config & conf)
    { return new T(obs, conf); }
 public:
  explicit ObsErrorMaker(const std::string & name) : ObsErrorFactory<MODEL>(name) {}
};

// =============================================================================

template <typename MODEL>
ObsErrorFactory<MODEL>::ObsErrorFactory(const std::string & name) {
  if (getMakers().find(name) != getMakers().end()) {
    LOG(Error) << name << " already registered in observation error factory.";
    ABORT("Element already registered in ObsErrorFactory.");
  }
  getMakers()[name] = this;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
ObsErrorBase<MODEL>* ObsErrorFactory<MODEL>::create(const ObsOperator_ & obs,
                                                    const util::Config & conf) {
  const std::string id = conf.getData("covariance");
  typename std::map<std::string, ObsErrorFactory<MODEL>*>::iterator
    jerr = getMakers().find(id);
  if (jerr == getMakers().end()) {
    LOG(Error) << id << " does not exist in observation error factory.";
    ABORT("Element does not exist in ObsErrorFactory.");
  }
  return jerr->second->make(obs, conf);
}

// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_BASE_OBSERRORBASE_H_
