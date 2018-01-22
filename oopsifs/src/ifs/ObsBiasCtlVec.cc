/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#include "ifs/ObsBiasCtlVec.h"

#include <algorithm>
#include <string>

#include "eckit/config/LocalConfiguration.h"
#include "ifs/ObsBiasCovariance.h"
#include "util/DateTime.h"
#include "util/Logger.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
ObsBiasCtlVec::ObsBiasCtlVec (const ObsBiasCovariance & cov)
  : ctlvec_(0),ctlvec2_(0)
{
  ifs_obsbiasctlvec_create_f90(ctlvec_, cov.toFortran());
  ifs_obsbiasctlvec_zero_f90(ctlvec_);
  obsbias_tcv_ctlvec_create_f90(ctlvec2_, cov.toFortran2());
  obsbias_tcv_ctlvec_zero_f90(ctlvec2_);
  Log::info() << "ObsBiasCtlVec constructed." << std::endl;
}
// -----------------------------------------------------------------------------
ObsBiasCtlVec::ObsBiasCtlVec(const ObsBiasCovariance & cov,
                             const ObsBiasCtlVec & other)
  : ctlvec_(0),ctlvec2_(0)
{

  ifs_obsbiasctlvec_create_f90(ctlvec_, cov.toFortran());
  ifs_obsbiasctlvec_copy_f90(ctlvec_,other.ctlvec_);
  obsbias_tcv_ctlvec_create_f90(ctlvec2_, cov.toFortran2());
  obsbias_tcv_ctlvec_copy_f90(ctlvec2_,other.ctlvec2_);

  Log::info() << "ObsBiasCtlVec constructed." << std::endl;
}
// -----------------------------------------------------------------------------
ObsBiasCtlVec::ObsBiasCtlVec(const ObsBiasCtlVec & other, const bool copy)
  : ctlvec_(0),ctlvec2_(0)
{
  ifs_obsbiasctlvec_clone_f90(ctlvec_,other.ctlvec_);
  obsbias_tcv_ctlvec_clone_f90(ctlvec2_,other.ctlvec2_);
  if(copy) {
    ifs_obsbiasctlvec_copy_f90(ctlvec_,other.ctlvec_);
    obsbias_tcv_ctlvec_copy_f90(ctlvec2_,other.ctlvec2_);
  }
  Log::info() << "ObsBiasCtlVec copy-created." << std::endl;
}
// -----------------------------------------------------------------------------
ObsBiasCtlVec::~ObsBiasCtlVec() {
  ifs_obsbiasctlvec_delete_f90(ctlvec_);
  obsbias_tcv_ctlvec_delete_f90(ctlvec2_);
  Log::info() << "ObsBiasCtlVec destructed" << std::endl;
}
// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
ObsBiasCtlVec & ObsBiasCtlVec::operator=(const ObsBiasCtlVec & rhs) {
  ifs_obsbiasctlvec_copy_f90(ctlvec_,rhs.ctlvec_);
  obsbias_tcv_ctlvec_copy_f90(ctlvec2_,rhs.ctlvec2_);
  Log::info() << "ObsBiasCtlVec copied" << std::endl;
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasCtlVec & ObsBiasCtlVec::operator+=(const ObsBiasCtlVec & dx) {
  ifs_obsbiasctlvec_self_add_f90(ctlvec_,dx.ctlvec_);
  obsbias_tcv_ctlvec_self_add_f90(ctlvec2_,dx.ctlvec2_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasCtlVec & ObsBiasCtlVec::operator-=(const ObsBiasCtlVec & dx) {
  ifs_obsbiasctlvec_self_sub_f90(ctlvec_,dx.ctlvec_);
  obsbias_tcv_ctlvec_self_sub_f90(ctlvec2_,dx.ctlvec2_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasCtlVec & ObsBiasCtlVec::operator*=(const double & zz) {
  ifs_obsbiasctlvec_self_mul_f90(ctlvec_,zz);
  obsbias_tcv_ctlvec_self_mul_f90(ctlvec2_,zz);
  return *this;
}
// -----------------------------------------------------------------------------
void ObsBiasCtlVec::zero() {
  ifs_obsbiasctlvec_zero_f90(ctlvec_);
  obsbias_tcv_ctlvec_zero_f90(ctlvec2_);
}
// -----------------------------------------------------------------------------
void ObsBiasCtlVec::axpy(const double & zz, const ObsBiasCtlVec & dx,
                       const bool check) {
  ifs_obsbiasctlvec_axpy_f90(ctlvec_,zz,dx.ctlvec_);
  obsbias_tcv_ctlvec_axpy_f90(ctlvec2_,zz,dx.ctlvec2_);
}
// -----------------------------------------------------------------------------
//void ObsBiasCtlVec::schur_product_with(const ObsBiasCtlVec & dx) {
//  ctlvec_->schur_product_with(*dx.ctlvec_);
//}
// -----------------------------------------------------------------------------
double ObsBiasCtlVec::dot_product_with(const ObsBiasCtlVec & other) const {
  double zz,zz2;
  ifs_obsbiasctlvec_dot_prod_f90(ctlvec_,other.ctlvec_,zz);
  obsbias_tcv_ctlvec_dot_prod_f90(ctlvec2_,other.ctlvec2_,zz2);
  zz+=zz2;
  Log::info() << "ObsBiasCtlVec::dot_product_with = " << zz << zz2 << std::endl;
  return zz;
}
// -----------------------------------------------------------------------------
void ObsBiasCtlVec::random() {
  ifs_obsbiasctlvec_random_f90(ctlvec_);
  obsbias_tcv_ctlvec_random_f90(ctlvec2_);
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
//void ObsBiasCtlVec::read(const eckit::Configuration & files) {
//  ctlvec_->read(files);
//}
// -----------------------------------------------------------------------------
//void ObsBiasCtlVec::write(const eckit::Configuration & files) const {
//  ctlvec_->write(files);
//}
// -----------------------------------------------------------------------------
void ObsBiasCtlVec::print(std::ostream & os) const {
  
}
// -----------------------------------------------------------------------------

}  // namespace ifs
