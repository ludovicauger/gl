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

#ifndef OOPS_ASSIMILATION_CONTROLVARIABLE_H_
#define OOPS_ASSIMILATION_CONTROLVARIABLE_H_

#include <boost/foreach.hpp>
#include <boost/ptr_container/ptr_deque.hpp>
#include <string>

#include "logger/Logger.h"
#include "oops/base/Geometry.h"
#include "util/Config.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace util {
  class Config;
}

namespace oops {
  class Geometry;

/// Control variable
/*!
 * The control variable acts as a container for the inputs of the variational
 * data assimilation cost functions in physical space.
 * That includes the states at the start the assimilation window or of each
 * sub-window but also additional variables such as model bias, VarBC
 * coefficients, or other control variables for algorithms that use them.
 * This is mostly a convenience class that is used to keep things together
 * and reduce the number of arguments to be passed around.
 */

template<typename MODEL> class ControlVariable;

template<typename MODEL>
std::ostream & operator<< (std::ostream &, const ControlVariable<MODEL> &);

// -----------------------------------------------------------------------------
template<typename MODEL> class ControlVariable
    : private util::ObjectCounter<ControlVariable<MODEL> > {
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ObsAuxControl         ObsAuxCtrl_;
  typedef typename MODEL::State                 State_;

 public:
/// The arguments define the number of sub-windows and the resolution
  ControlVariable(const util::Config &, const Geometry &);
  explicit ControlVariable(const ControlVariable &);
  ~ControlVariable();

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< <> (std::ostream &, const ControlVariable &);

/// Get model space control variable
  unsigned nsubwin() const {return state4d_.size();}
  State_ & operator[](const int ii) {return state4d_[ii];}
  const State_ & operator[](const int ii) const {return state4d_[ii];}

/// Get augmented model control variable
  ModelAuxCtrl_ & modVar() {return modbias_;}
  const ModelAuxCtrl_ & modVar() const {return modbias_;}

/// Get augmented observation control variable
  ObsAuxCtrl_ & obsVar() {return obsbias_;}
  const ObsAuxCtrl_ & obsVar() const {return obsbias_;}

  static const std::string classname() {return "ControlVariable";}
 private:
  ControlVariable & operator= (const ControlVariable &);  // No assignment

  boost::ptr_deque<State_> state4d_;
  ModelAuxCtrl_ modbias_;  // not only for bias, better name?
  ObsAuxCtrl_ obsbias_;    // not only for bias, better name?
};

// =============================================================================

template<typename MODEL>
ControlVariable<MODEL>::ControlVariable(const util::Config & conf,
                                        const Geometry & resol)
  : modbias_(conf), obsbias_(conf)
{
  unsigned nbg = conf.getElementSize("state");
  LOG(Debug) << "ControlVariable: reading " << nbg << " states.";

  for (unsigned jsub = 0; jsub < nbg; ++jsub) {
    util::Config file(conf, "state", jsub);
    LOG(Debug) << "ControlVariable:reading\n" << file;
    State_ * js = new State_(resol, file);
    LOG(Debug) << "ControlVariable:ControlVariable: read bg at " << js->validTime();
    state4d_.push_back(js);
  }
  LOG(Trace) << "ControlVariable constructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlVariable<MODEL>::ControlVariable(const ControlVariable & other)
  : modbias_(other.modbias_), obsbias_(other.obsbias_)
{
  BOOST_FOREACH(const State_ & js, other.state4d_)
    state4d_.push_back(new State_(js));
  LOG(Trace) << "ControlVariable copied.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlVariable<MODEL>::~ControlVariable() {
  LOG(Trace) << "ControlVariable destructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void ControlVariable<MODEL>::read(const util::Config & config) {
  unsigned nbs = config.getElementSize("state");
  ASSERT(state4d_.size() == nbs);
  unsigned jsub = 0;
  BOOST_FOREACH(State_ & js, state4d_) {
    util::Config stateConfig(config, "state", jsub);
    LOG(Debug) << "ControlVariable:read\n" << stateConfig;
    js.read(stateConfig);
    ++jsub;
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void ControlVariable<MODEL>::write(const util::Config & config) const {
  unsigned nbs = config.getElementSize("state");
  ASSERT(state4d_.size() == nbs);
  unsigned int jsub = 0;
  BOOST_FOREACH(const State_ & js, state4d_) {
    util::Config stateConfig(config, "state", jsub);
    LOG(Debug) << "ControlVariable:write\n" << stateConfig;
    js.write(stateConfig);
    ++jsub;
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const ControlVariable<MODEL> & xx) {
  for (unsigned jsub = 0; jsub < xx.nsubwin(); ++jsub) {
    outs << xx[jsub];
  }
  return outs;
}

// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_ASSIMILATION_CONTROLVARIABLE_H_
