/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_INTERFACE_OBSAUXCTLVEC_H_
#define OOPS_INTERFACE_OBSAUXCTLVEC_H_

#include <iostream>
#include <string>

#include <boost/scoped_ptr.hpp>

#include "oops/interface/ObsAuxControl.h"

#include "util/Logger.h"
#include "util/ObjectCounter.h"
#include "util/Printable.h"
#include "util/Timer.h"

namespace eckit {
  class Configuration;
}

namespace oops {

// -----------------------------------------------------------------------------

template <typename MODEL>
class ObsAuxCtlVec : public util::Printable,
                     private util::ObjectCounter<ObsAuxCtlVec<MODEL> > {
  typedef typename MODEL::ObsAuxCtlVec     ObsAuxCtlVec_;
  typedef typename MODEL::ObsAuxCovariance ObsAuxCovariance_;
  typedef ObsAuxControl<MODEL>             ObsAuxControl_;

 public:
  static const std::string classname() {return "oops::ObsAuxCtlVec";}

/// Constructor, destructor
  ObsAuxCtlVec(const ObsAuxCovariance_ &);
  ObsAuxCtlVec(const ObsAuxCovariance_ &, const ObsAuxCtlVec &);
  ObsAuxCtlVec(const ObsAuxCtlVec &, const bool copy = true);
  ~ObsAuxCtlVec();

/// Interfacing
  const ObsAuxCtlVec_ & obsAuxCtlVec() const {return *aux_;}
  ObsAuxCtlVec_ & obsAuxCtlVec() {return *aux_;}

/// Linear algebra operators
  void zero();
  ObsAuxCtlVec & operator=(const ObsAuxCtlVec &);
  ObsAuxCtlVec & operator+=(const ObsAuxCtlVec &);
  ObsAuxCtlVec & operator-=(const ObsAuxCtlVec &);
  ObsAuxCtlVec & operator*=(const double &);
  void axpy(const double &, const ObsAuxCtlVec &);
  double dot_product_with(const ObsAuxCtlVec &) const;

/// I/O and diagnostics
  void read(const eckit::Configuration &);
  void write(const eckit::Configuration &) const;
  double norm() const;

 private:
  void print(std::ostream &) const;
  boost::scoped_ptr<ObsAuxCtlVec_> aux_;
};

// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL>::ObsAuxCtlVec(const ObsAuxCovariance_ & cov) 
  : aux_()
{
  Log::trace() << "ObsAuxCtlVec<MODEL>::ObsAuxCtlVec starting" << std::endl;
  util::Timer timer(classname(), "ObsAuxCtlVec");
  aux_.reset(new ObsAuxCtlVec_(cov));
  Log::trace() << "ObsAuxCtlVec<MODEL>::ObsAuxCtlVec done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL>::ObsAuxCtlVec(const ObsAuxCovariance_ & cov,
                                  const ObsAuxCtlVec & other) 
  : aux_()
{
  Log::trace() << "ObsAuxCtlVec<MODEL>::ObsAuxCtlVec interpolated starting" << std::endl;
  util::Timer timer(classname(), "ObsAuxCtlVec");
  aux_.reset(new ObsAuxCtlVec_(cov, *other.aux_));
  Log::trace() << "ObsAuxCtlVec<MODEL>::ObsAuxCtlVec interpolated done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL>::ObsAuxCtlVec(const ObsAuxCtlVec & other,
                                  const bool copy) 
  : aux_()
{
  Log::trace() << "ObsAuxCtlVec<MODEL>::ObsAuxCtlVec copy starting" << std::endl;
  util::Timer timer(classname(), "ObsAuxCtlVec");
  aux_.reset(new ObsAuxCtlVec_(*other.aux_, copy));
  Log::trace() << "ObsAuxCtlVec<MODEL>::ObsAuxCtlVec copy done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL>::~ObsAuxCtlVec() {
  Log::trace() << "ObsAuxCtlVec<MODEL>::~ObsAuxCtlVec starting" << std::endl;
  util::Timer timer(classname(), "~ObsAuxCtlVec");
  aux_.reset();
  Log::trace() << "ObsAuxCtlVec<MODEL>::~ObsAuxCtlVec done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ObsAuxCtlVec<MODEL>::zero() {
  Log::trace() << "ObsAuxCtlVec<MODEL>::zero starting" << std::endl;
  util::Timer timer(classname(), "zero");
  aux_->zero();
  Log::trace() << "ObsAuxCtlVec<MODEL>::zero done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL> & ObsAuxCtlVec<MODEL>::operator=(const ObsAuxCtlVec & rhs) {
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator= starting" << std::endl;
  util::Timer timer(classname(), "operator=");
  *aux_ = *rhs.aux_;
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator= done" << std::endl;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL> & ObsAuxCtlVec<MODEL>::operator+=(const ObsAuxCtlVec & rhs) {
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator+= starting" << std::endl;
  util::Timer timer(classname(), "operator+=");
  *aux_ += *rhs.aux_;
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator+= done" << std::endl;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL> & ObsAuxCtlVec<MODEL>::operator-=(const ObsAuxCtlVec & rhs) {
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator-= starting" << std::endl;
  util::Timer timer(classname(), "operator-=");
  *aux_ -= *rhs.aux_;
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator-= done" << std::endl;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ObsAuxCtlVec<MODEL> & ObsAuxCtlVec<MODEL>::operator*=(const double & zz) {
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator*= starting" << std::endl;
  util::Timer timer(classname(), "operator*=");
  *aux_ *= zz;
  Log::trace() << "ObsAuxCtlVec<MODEL>::operator*= done" << std::endl;
  return *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ObsAuxCtlVec<MODEL>::axpy(const double & zz, const ObsAuxCtlVec & dx) {
  Log::trace() << "ObsAuxCtlVec<MODEL>::axpy starting" << std::endl;
  util::Timer timer(classname(), "axpy");
  aux_->axpy(zz, *dx.aux_);
  Log::trace() << "ObsAuxCtlVec<MODEL>::axpy done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
double ObsAuxCtlVec<MODEL>::dot_product_with(const ObsAuxCtlVec & dx) const {
  Log::trace() << "ObsAuxCtlVec<MODEL>::dot_product_with starting" << std::endl;
  util::Timer timer(classname(), "dot_product_with");
  double zz = aux_->dot_product_with(*dx.aux_);
  Log::trace() << "ObsAuxCtlVec<MODEL>::dot_product_with done" << std::endl;
  return zz;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ObsAuxCtlVec<MODEL>::read(const eckit::Configuration & conf) {
  Log::trace() << "ObsAuxCtlVec<MODEL>::read starting" << std::endl;
  util::Timer timer(classname(), "read");
  aux_->read(conf);
  Log::trace() << "ObsAuxCtlVec<MODEL>::read done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ObsAuxCtlVec<MODEL>::write(const eckit::Configuration & conf) const {
  Log::trace() << "ObsAuxCtlVec<MODEL>::write starting" << std::endl;
  util::Timer timer(classname(), "write");
  aux_->write(conf);
  Log::trace() << "ObsAuxCtlVec<MODEL>::write done" << std::endl;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
double ObsAuxCtlVec<MODEL>::norm() const {
  Log::trace() << "ObsAuxCtlVec<MODEL>::norm starting" << std::endl;
  util::Timer timer(classname(), "norm");
  double zz = aux_->norm();
  Log::trace() << "ObsAuxCtlVec<MODEL>::norm done" << std::endl;
  return zz;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ObsAuxCtlVec<MODEL>::print(std::ostream & os) const {
  Log::trace() << "ObsAuxCtlVec<MODEL>::print starting" << std::endl;
  util::Timer timer(classname(), "print");
  os << *aux_;
  Log::trace() << "ObsAuxCtlVec<MODEL>::print done" << std::endl;
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_INTERFACE_OBSAUXCTLVEC_H_
