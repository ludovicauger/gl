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

#ifndef OOPS_ASSIMILATION_STATE4D_H_
#define OOPS_ASSIMILATION_STATE4D_H_

#include <boost/foreach.hpp>
#include <boost/ptr_container/ptr_vector.hpp>
#include <string>

#include "logger/Logger.h"
#include "util/Config.h"

namespace oops {

/// Four dimensional state
/*!
 *  The 4D state is mostly used as part of the VDA control variable.
 */

// -----------------------------------------------------------------------------
template<typename MODEL> class State4D {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::State                 State_;

 public:
  static const std::string classname() {return "State4D";}

/// The arguments define the number of sub-windows and the resolution
  State4D(const util::Config &, const Geometry_ &);
  explicit State4D(const State4D &);
  ~State4D();

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  std::ostream & printForHumans(std::ostream &) const;

/// Get model space control variable
  bool checkStatesNumber(const int nn) const {return state4d_.size() == nn;}
  State_ & operator[](const int ii) {return state4d_[ii];}
  const State_ & operator[](const int ii) const {return state4d_[ii];}

 private:
  State4D & operator= (const State4D &);  // No assignment

  boost::ptr_vector<State_> state4d_;
};

// =============================================================================

template<typename MODEL>
State4D<MODEL>::State4D(const util::Config & conf, const Geometry_ & resol) {
  unsigned nbg = conf.getElementSize("state");
  LOG(Debug) << "State4D: reading " << nbg << " states.";

  for (unsigned jsub = 0; jsub < nbg; ++jsub) {
    util::Config file(conf, "state", jsub);
    LOG(Debug) << "State4D:reading\n" << file;
    State_ * js = new State_(resol, file);
    LOG(Debug) << "State4D:State4D: read bg at " << js->validTime();
    state4d_.push_back(js);
  }
  LOG(Trace) << "State4D constructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
State4D<MODEL>::State4D(const State4D & other) {
  BOOST_FOREACH(const State_ & js, other.state4d_)
    state4d_.push_back(new State_(js));
  LOG(Trace) << "State4D copied.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
State4D<MODEL>::~State4D() {
  LOG(Trace) << "State4D destructed.";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void State4D<MODEL>::read(const util::Config & config) {
  unsigned nbs = config.getElementSize("state");
  ASSERT(state4d_.size() == nbs);
  unsigned jsub = 0;
  BOOST_FOREACH(State_ & js, state4d_) {
    util::Config stateConfig(config, "state", jsub);
    LOG(Debug) << "State4D:read\n" << stateConfig;
    js.read(stateConfig);
    ++jsub;
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void State4D<MODEL>::write(const util::Config & config) const {
  unsigned nbs = config.getElementSize("state");
  ASSERT(state4d_.size() == nbs);
  unsigned int jsub = 0;
  BOOST_FOREACH(const State_ & js, state4d_) {
    util::Config stateConfig(config, "state", jsub);
    LOG(Debug) << "State4D:write\n" << stateConfig;
    js.write(stateConfig);
    ++jsub;
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
std::ostream & State4D<MODEL>::printForHumans(std::ostream & outs) const {
  BOOST_FOREACH(const State_ & js, state4d_) {
    outs << js;
  }
  return outs;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const State4D<MODEL> & xx) {
  return xx.printForHumans(outs);
}

// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_ASSIMILATION_STATE4D_H_
