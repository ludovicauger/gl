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

#ifndef OOPS_ASSIMILATION_MINIMIZER_H_
#define OOPS_ASSIMILATION_MINIMIZER_H_

#include <boost/noncopyable.hpp>
#include <map>
#include <string>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "util/Config.h"
#include "util/abor1_cpp.h"

namespace oops {

// -----------------------------------------------------------------------------

/// A Minimizer knows how to minimize a cost function
template<typename MODEL> class Minimizer : private boost::noncopyable {
 public:
  virtual ~Minimizer() {}
  virtual ControlIncrement<MODEL> * minimize(const util::Config &) =0;
  virtual const std::string classname() const =0;
};

// -----------------------------------------------------------------------------

/// Minimizer Factory
template <typename MODEL>
class MinFactory {
  typedef CostFunction<MODEL>        CostFct_;
 public:
  static Minimizer<MODEL> * create(const util::Config &, const CostFct_ &);
  virtual ~MinFactory() { getMakers().clear(); }
 protected:
  explicit MinFactory(const std::string &);
 private:
  virtual Minimizer<MODEL> * make(const util::Config &, const CostFct_ &) =0;
  static std::map < std::string, MinFactory<MODEL> * > & getMakers() {
    static std::map < std::string, MinFactory<MODEL> * > makers_;
    return makers_;
  }
};

// -----------------------------------------------------------------------------

template<class MODEL, class FCT>
class MinMaker : public MinFactory<MODEL> {
  typedef CostFunction<MODEL>        CostFct_;
  virtual Minimizer<MODEL> * make(const util::Config & conf, const CostFct_ & J) {
    return new FCT(conf, J);
  }
 public:
  explicit MinMaker(const std::string & name) : MinFactory<MODEL>(name) {}
};

// =============================================================================

template <typename MODEL>
MinFactory<MODEL>::MinFactory(const std::string & name) {
  if (getMakers().find(name) != getMakers().end()) {
    LOG(Error) << name << " already registered in minimizer factory.";
    ABORT("Element already registered in MinFactory.");
  }
  getMakers()[name] = this;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
Minimizer<MODEL>* MinFactory<MODEL>::create(const util::Config & config,
                                            const CostFct_ & J) {
  std::string id = config.getData("algorithm");
  LOG(Trace) << "Minimizer algorithm=" << id;
  typename std::map<std::string, MinFactory<MODEL>*>::iterator j = getMakers().find(id);
  if (j == getMakers().end()) {
    LOG(Error) << id << " does not exist in minimizer factory.";
    ABORT("Element does not exist in MinFactory.");
  }
  return (*j).second->make(config, J);
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_MINIMIZER_H_
