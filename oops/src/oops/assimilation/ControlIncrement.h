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

#include <boost/ptr_container/ptr_deque.hpp>
#include <boost/ptr_container/ptr_vector.hpp>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "logger/Logger.h"
#include "oops/assimilation/ControlVariable.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/asser1.h"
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

template<typename MODEL> class ControlIncrement;

template<typename MODEL>
std::ostream & operator<< (std::ostream &, const ControlIncrement<MODEL> &);

// -----------------------------------------------------------------------------
template<typename MODEL> class ControlIncrement
    : private util::ObjectCounter<ControlIncrement<MODEL> > {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelAuxIncrement     ModelAuxIncr_;
  typedef typename MODEL::ObsAuxIncrement       ObsAuxIncr_;
  typedef ControlVariable<MODEL>     CtrlVar_;

 public:
/// Constructor, destructor
  ControlIncrement(boost::ptr_vector<Increment_> &, const util::Duration &);
  ControlIncrement(const ControlIncrement &);
  ControlIncrement(const ControlIncrement &, const util::Config &);
  ~ControlIncrement();

/// Linear algebra operators
  void diff(const CtrlVar_ &, const CtrlVar_ &);
  ControlIncrement & operator=(const ControlIncrement &);
  ControlIncrement & operator+=(const ControlIncrement &);
  ControlIncrement & operator-=(const ControlIncrement &);
  ControlIncrement & operator*=(const double);
  void zero();
  void zeroAD();
  void axpy(const double, const ControlIncrement &);
  void updateControlVariable(CtrlVar_ &) const;
  double dot_product_with(const ControlIncrement &) const;

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< <> (std::ostream &, const ControlIncrement &);
  double norm() const;

/// Get model space control variable
  Increment_ & operator[](const int ii) {return incr4d_[ii];}
  const Increment_ & operator[](const int ii) const {return incr4d_[ii];}
  void shift_front();
  void shift_back();

/// Get augmented model control variable
  ModelAuxIncr_ & modVar() {return modbias_;}
  const ModelAuxIncr_ & modVar() const {return modbias_;}

/// Get augmented observation control variable
  ObsAuxIncr_ & obsVar() {return obsbias_;}
  const ObsAuxIncr_ & obsVar() const {return obsbias_;}

  static const std::string classname() {return "ControlIncrement";}
 private:

  boost::ptr_deque<Increment_> incr4d_;
  ModelAuxIncr_ modbias_;   // not only for bias, better name?
  ObsAuxIncr_   obsbias_;   // not only for bias, better name?

  util::Duration interval_;
};

// =============================================================================

template<typename MODEL>
ControlIncrement<MODEL>::ControlIncrement(boost::ptr_vector<Increment_> & incr4d,
                                          const util::Duration & dt)
  : incr4d_(), modbias_(), obsbias_(), interval_(dt)
{
  incr4d_.transfer(incr4d_.end(), incr4d);
  LOG(Trace) << "ControlIncrement:ControlIncrement created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL>::ControlIncrement(const ControlIncrement & other)
  : incr4d_(), modbias_(other.modbias_), obsbias_(other.obsbias_),
    interval_(other.interval_)
{
  BOOST_FOREACH(const Increment_ & jx, other.incr4d_) {
    incr4d_.push_back(new Increment_(jx));
  }
  LOG(Trace) << "ControlIncrement:ControlIncrement copied.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL>::ControlIncrement(const ControlIncrement & other,
                                          const util::Config & tlConf)
  : incr4d_(), modbias_(other.modbias_), obsbias_(other.obsbias_),
    interval_(other.interval_)
{
  ASSERT(tlConf.empty());  // Change of resolution not implemented yet
  BOOST_FOREACH(const Increment_ & jx, other.incr4d_) {
    incr4d_.push_back(new Increment_(jx));
  }
  LOG(Trace) << "ControlIncrement:ControlIncrement copied.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL>::~ControlIncrement() {}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::diff(const CtrlVar_ & cv1, const CtrlVar_ & cv2)
{
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    incr4d_[jsub].diff(cv1[jsub], cv2[jsub]);
  }
}
// -----------------------------------------------------------------------------
template<typename MODEL> ControlIncrement<MODEL> &
  ControlIncrement<MODEL>::operator=(const ControlIncrement & rhs)
{
  incr4d_ = rhs.incr4d_;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL> ControlIncrement<MODEL> &
  ControlIncrement<MODEL>::operator+=(const ControlIncrement & rhs)
{
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    incr4d_[jsub] += rhs[jsub];
  }
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL> ControlIncrement<MODEL> &
  ControlIncrement<MODEL>::operator-=(const ControlIncrement & rhs)
{
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    incr4d_[jsub] -= rhs[jsub];
  }
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ControlIncrement<MODEL> & ControlIncrement<MODEL>::operator*=(const double zz) {
  BOOST_FOREACH(Increment_ & jx, incr4d_) jx *= zz;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::zero() {
  BOOST_FOREACH(Increment_ & jx, incr4d_) jx.zero();
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::zeroAD() {
  BOOST_FOREACH(Increment_ & jx, incr4d_) jx.zero(interval_);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::shift_front() {
  LOG(Debug) << "ControlIncrement:shift_front by " << interval_;
  incr4d_.pop_back();
  Increment_ * init = new Increment_(incr4d_.front());
  init->zero(-interval_);
  incr4d_.push_front(init);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::shift_back() {
  LOG(Debug) << "ControlIncrement:shift_back by = " << interval_;
  incr4d_.pop_front();
  Increment_ * final = new Increment_(incr4d_.back());
  final->zero(interval_);
  incr4d_.push_back(final);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::axpy(const double zz, const ControlIncrement & rhs) {
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    incr4d_[jsub].axpy(zz, rhs[jsub]);
  }
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::updateControlVariable(CtrlVar_ & xx) const {
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    xx[jsub] += incr4d_[jsub];
  }
}
// -----------------------------------------------------------------------------
template<typename MODEL>
double ControlIncrement<MODEL>::norm() const {
// Could write optimized version knowing both args are the same... YT
  const double zz = dot_product(*this, *this);
  return sqrt(zz);
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::read(const util::Config & config) {
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    std::stringstream ss;
    ss << jsub+1;
    std::string query = "increment[@indx='" + ss.str() + "']";
    util::Config fileConfig(config);
    fileConfig.setCurrentNode(query);

    LOG(Configs) << "ControlIncrement:read reading " << "\n" << fileConfig;
    incr4d_[jsub].read(fileConfig);
    LOG(Info) << "ControlIncrement:read increment\n" << incr4d_[jsub];
  }
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ControlIncrement<MODEL>::write(const util::Config & config) const {
  BOOST_FOREACH(const Increment_ & jx, incr4d_) jx.write(config);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
std::ostream & operator<<(std::ostream & outs, const ControlIncrement<MODEL> & dx) {
  for (unsigned jsub = 0; jsub < dx.incr4d_.size(); ++jsub) {
    outs << dx[jsub];
  }
  return outs;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
double ControlIncrement<MODEL>::dot_product_with(const ControlIncrement & x2) const {
  double zz = 0.0;
  for (unsigned jsub = 0; jsub < incr4d_.size(); ++jsub) {
    zz += dot_product(incr4d_[jsub], x2.incr4d_[jsub]);
  }
  return zz;
}
// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_ASSIMILATION_CONTROLINCREMENT_H_
