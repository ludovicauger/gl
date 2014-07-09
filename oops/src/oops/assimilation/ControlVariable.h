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

#include <string>

#include "util/Config.h"
#include "util/ObjectCounter.h"
#include "oops/assimilation/State4D.h"

namespace oops {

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
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ObsAuxControl         ObsAuxCtrl_;
  typedef State4D<MODEL>             State4D_;

 public:
  static const std::string classname() {return "ControlVariable";}

/// The arguments define the number of sub-windows and the resolution
  ControlVariable(const util::Config &, const Geometry_ &);
  explicit ControlVariable(const ControlVariable &);
  ~ControlVariable();

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< <> (std::ostream &, const ControlVariable &);

/// Get state control variable
  State4D_ & state() {return state4d_;}
  const State4D_ & state() const {return state4d_;}

/// Get augmented model control variable
  ModelAuxCtrl_ & modVar() {return modbias_;}
  const ModelAuxCtrl_ & modVar() const {return modbias_;}

/// Get augmented observation control variable
  ObsAuxCtrl_ & obsVar() {return obsbias_;}
  const ObsAuxCtrl_ & obsVar() const {return obsbias_;}

 private:
  ControlVariable & operator= (const ControlVariable &);  // No assignment

  State4D_ state4d_;
  ModelAuxCtrl_ modbias_;  // not only for bias, better name?
  ObsAuxCtrl_ obsbias_;    // not only for bias, better name?
};

// =============================================================================

template<typename MODEL>
ControlVariable<MODEL>::ControlVariable(const util::Config & conf,
                                        const Geometry_ & resol)
  : state4d_(conf, resol),
    modbias_(util::Config(conf, "ModelBias", true), resol),
    obsbias_(util::Config(conf, "ObsBias", true))
{}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlVariable<MODEL>::ControlVariable(const ControlVariable & other)
  : state4d_(other.state4d_), modbias_(other.modbias_), obsbias_(other.obsbias_) {}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlVariable<MODEL>::~ControlVariable() {}

// -----------------------------------------------------------------------------

template<typename MODEL>
void ControlVariable<MODEL>::read(const util::Config & config) {
  state4d_.read(config);
  modbias_.read(config);
  obsbias_.read(config);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void ControlVariable<MODEL>::write(const util::Config & config) const {
  state4d_.write(config);
  modbias_.write(config);
  obsbias_.write(config);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const ControlVariable<MODEL> & xx) {
  outs << xx.state4d_;
  outs << xx.modbias_;
  outs << xx.obsbias_;
  return outs;
}

// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_ASSIMILATION_CONTROLVARIABLE_H_
