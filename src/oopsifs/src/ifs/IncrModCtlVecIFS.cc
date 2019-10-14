/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#include "ifs/IncrModCtlVecIFS.h"

#include <algorithm>
#include <string>

#include "eckit/config/LocalConfiguration.h"
#include "ifs/ErrorCovariance3D.h"
#include "ifs/GeometryIFS.h"
#include "util/DateTime.h"
#include "util/Logger.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
IncrModCtlVecIFS::IncrModCtlVecIFS (const GeometryIFS & resol, 
                                  const ErrorCovariance3D & cov)
  : ctlvec_(0), resol_(resol), covar_(cov) 
{
  ifs_modctlvec_create_f90(ctlvec_, resol_.toFortran(),covar_.toFortran());
  ifs_modctlvec_zero_f90(ctlvec_);
  Log::trace() << "IncrModCtlVecIFS constructed." << std::endl;
}
// -----------------------------------------------------------------------------
IncrModCtlVecIFS::IncrModCtlVecIFS(const GeometryIFS & resol, 
                                 const ErrorCovariance3D & cov,
                                 const IncrModCtlVecIFS & other)
  : ctlvec_(0),resol_(resol), covar_(cov)
{
  ifs_modctlvec_create_f90(ctlvec_, resol_.toFortran(),covar_.toFortran());
  ifs_modctlvec_copy_f90(ctlvec_,other.ctlvec_);
  Log::trace() << "IncrModCtlVecIFS constructed from other." << std::endl;
}
// -----------------------------------------------------------------------------
IncrModCtlVecIFS::IncrModCtlVecIFS(const IncrModCtlVecIFS & other, const bool copy)
  : ctlvec_(0),resol_(other.resol_), covar_(other.covar_)
{
  ifs_modctlvec_create_f90(ctlvec_,resol_.toFortran(),covar_.toFortran());
  if(copy) {
    ifs_modctlvec_copy_f90(ctlvec_,other.ctlvec_);
  }
  Log::trace() << "IncrModCtlVecIFS copy-created." << std::endl;
}
// -----------------------------------------------------------------------------
IncrModCtlVecIFS::~IncrModCtlVecIFS() {
  ifs_modctlvec_delete_f90(ctlvec_);
  Log::trace() << "IncrModCtlVecIFS destructed" << std::endl;
}
// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
IncrModCtlVecIFS & IncrModCtlVecIFS::operator=(const IncrModCtlVecIFS & rhs) {
  ifs_modctlvec_copy_f90(ctlvec_,rhs.ctlvec_);
  return *this;
}
// -----------------------------------------------------------------------------
IncrModCtlVecIFS & IncrModCtlVecIFS::operator+=(const IncrModCtlVecIFS & dx) {
  ifs_modctlvec_self_add_f90(ctlvec_,dx.ctlvec_);
  return *this;
}
// -----------------------------------------------------------------------------
IncrModCtlVecIFS & IncrModCtlVecIFS::operator-=(const IncrModCtlVecIFS & dx) {
  ifs_modctlvec_self_sub_f90(ctlvec_,dx.ctlvec_);
  return *this;
}
// -----------------------------------------------------------------------------
IncrModCtlVecIFS & IncrModCtlVecIFS::operator*=(const double & zz) {
  ifs_modctlvec_self_mul_f90(ctlvec_,zz);
  return *this;
}
// -----------------------------------------------------------------------------
void IncrModCtlVecIFS::zero() {
  ifs_modctlvec_zero_f90(ctlvec_);
}
// -----------------------------------------------------------------------------
void IncrModCtlVecIFS::axpy(const double & zz, const IncrModCtlVecIFS & dx,
                       const bool check) {
  ifs_modctlvec_axpy_f90(ctlvec_,zz,dx.ctlvec_);
}
// -----------------------------------------------------------------------------
//void IncrModCtlVecIFS::schur_product_with(const IncrModCtlVecIFS & dx) {
//  ctlvec_->schur_product_with(*dx.ctlvec_);
//}
// -----------------------------------------------------------------------------
double IncrModCtlVecIFS::dot_product_with(const IncrModCtlVecIFS & other) const {
  double zz;
  ifs_modctlvec_dot_prod_f90(ctlvec_,other.ctlvec_,covar_.toFortran(),zz);
  return zz;
}
// -----------------------------------------------------------------------------
void IncrModCtlVecIFS::random() {
  ifs_modctlvec_random_f90(ctlvec_);
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
//void IncrModCtlVecIFS::read(const eckit::Configuration & files) {
//  ctlvec_->read(files);
//}
// -----------------------------------------------------------------------------
//void IncrModCtlVecIFS::write(const eckit::Configuration & files) const {
//  ctlvec_->write(files);
//}
// -----------------------------------------------------------------------------
void IncrModCtlVecIFS::print(std::ostream & os) const {
  
}
// -----------------------------------------------------------------------------

}  // namespace ifs
