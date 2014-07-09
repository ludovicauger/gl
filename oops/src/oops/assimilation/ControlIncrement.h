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

#ifndef OOPS_ASSIMILATION_CONTROLINCREMENT_H_
#define OOPS_ASSIMILATION_CONTROLINCREMENT_H_

#include <sstream>
#include <string>

#include "logger/Logger.h"
#include "oops/assimilation/Increment4D.h"
#include "util/Config.h"
#include "util/ObjectCounter.h"
#include "util/dot_product.h"

namespace oops {

/// Control variable increment
/*!
 * The control variable acts as a container for the inputs of the variational
 * data assimilation cost functions in physical space.
 * That includes the states at the start the assimilation window or of each
 * sub-window but also additional variables such as model bias, VarBC
 * coefficients, or other control variables for algorithms that use them.
 * The control variable increment contains variations of the
 * control variable.
 */

template<typename MODEL> class CostJbTotal;

template<typename MODEL> class ControlIncrement;

template<typename MODEL>
std::ostream & operator<< (std::ostream &, const ControlIncrement<MODEL> &);

// -----------------------------------------------------------------------------
template<typename MODEL> class ControlIncrement
    : private util::ObjectCounter<ControlIncrement<MODEL> > {
  typedef typename MODEL::ModelAuxIncrement     ModelAuxIncr_;
  typedef typename MODEL::ObsAuxIncrement       ObsAuxIncr_;
  typedef CostJbTotal<MODEL>         JbTotal_;
  typedef Increment4D<MODEL>         Increment4D_;

 public:
  static const std::string classname() {return "ControlIncrement";}

/// Constructor, destructor
  explicit ControlIncrement(const JbTotal_ &);
  ControlIncrement(const ControlIncrement &, const bool copy = true);
  ControlIncrement(const ControlIncrement &, const util::Config &);
  ~ControlIncrement();

/// Linear algebra operators
  void zero();
  ControlIncrement & operator=(const ControlIncrement &);
  ControlIncrement & operator+=(const ControlIncrement &);
  ControlIncrement & operator-=(const ControlIncrement &);
  ControlIncrement & operator*=(const double);
  void axpy(const double, const ControlIncrement &);
  double dot_product_with(const ControlIncrement &) const;

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< <> (std::ostream &, const ControlIncrement &);

/// Get state control variable
  Increment4D_ & state() {return incrm4d_;}
  const Increment4D_ & state() const {return incrm4d_;}

/// Get augmented model control variable
  ModelAuxIncr_ & modVar() {return modbias_;}
  const ModelAuxIncr_ & modVar() const {return modbias_;}

/// Get augmented observation control variable
  ObsAuxIncr_ & obsVar() {return obsbias_;}
  const ObsAuxIncr_ & obsVar() const {return obsbias_;}

 private:
  Increment4D_  incrm4d_;
  ModelAuxIncr_ modbias_;   // not only for bias, better name?
  ObsAuxIncr_   obsbias_;   // not only for bias, better name?
};

// =============================================================================

template<typename MODEL>
ControlIncrement<MODEL>::ControlIncrement(const JbTotal_ & jb)
  : incrm4d_(jb.jbState()), modbias_(jb.jbModBias()), obsbias_(jb.jbObsBias())
{
  LOG(Trace) << "ControlIncrement:ControlIncrement created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL>::ControlIncrement(const ControlIncrement & other, const bool copy)
  : incrm4d_(other.incrm4d_, copy), modbias_(other.modbias_, copy),
    obsbias_(other.obsbias_, copy)
{
  LOG(Trace) << "ControlIncrement:ControlIncrement copied.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL>::ControlIncrement(const ControlIncrement & other,
                                          const util::Config & tlConf)
  : incrm4d_(other.incrm4d_, tlConf), modbias_(other.modbias_, tlConf),
    obsbias_(other.obsbias_, tlConf)
{
  LOG(Trace) << "ControlIncrement:ControlIncrement copied.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL>::~ControlIncrement() {}
// -----------------------------------------------------------------------------
template<typename MODEL> ControlIncrement<MODEL> &
ControlIncrement<MODEL>::operator=(const ControlIncrement & rhs) {
  incrm4d_ = rhs.incrm4d_;
  modbias_ = rhs.modbias_;
  obsbias_ = rhs.obsbias_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL> ControlIncrement<MODEL> &
ControlIncrement<MODEL>::operator+=(const ControlIncrement & rhs) {
  incrm4d_ += rhs.incrm4d_;
  modbias_ += rhs.modbias_;
  obsbias_ += rhs.obsbias_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL> ControlIncrement<MODEL> &
ControlIncrement<MODEL>::operator-=(const ControlIncrement & rhs) {
  incrm4d_ -= rhs.incrm4d_;
  modbias_ -= rhs.modbias_;
  obsbias_ -= rhs.obsbias_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL> & ControlIncrement<MODEL>::operator*=(const double zz) {
  incrm4d_ *= zz;
  modbias_ *= zz;
  obsbias_ *= zz;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::zero() {
  incrm4d_.zero();
  modbias_.zero();
  obsbias_.zero();
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::axpy(const double zz, const ControlIncrement & rhs) {
  incrm4d_.axpy(zz, rhs.incrm4d_);
  modbias_.axpy(zz, rhs.modbias_);
  obsbias_.axpy(zz, rhs.obsbias_);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::read(const util::Config & config) {
  incrm4d_.read(config);
  modbias_.read(config);
  obsbias_.read(config);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::write(const util::Config & config) const {
  incrm4d_.write(config);
  modbias_.write(config);
  obsbias_.write(config);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const ControlIncrement<MODEL> & dx) {
  outs << dx.incrm4d_;
  outs << dx.modbias_;
  outs << dx.obsbias_;
  return outs;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
double ControlIncrement<MODEL>::dot_product_with(const ControlIncrement & x2) const {
  double zz = 0.0;
  zz += dot_product(incrm4d_, x2.incrm4d_);
  zz += dot_product(modbias_, x2.modbias_);
  zz += dot_product(obsbias_, x2.obsbias_);
  return zz;
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_ASSIMILATION_CONTROLINCREMENT_H_
