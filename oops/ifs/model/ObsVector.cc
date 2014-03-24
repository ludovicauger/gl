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

#include "model/IfsFortran.h"
#include "model/ObsVector.h"
#include "util/asser1.h"

namespace ifs {
// -----------------------------------------------------------------------------
ObsVector::ObsVector() {
  ifs_obsvec_setup_f90(&f90ovec_);
  ASSERT(f90ovec_ != 0);
}
// -----------------------------------------------------------------------------
ObsVector::ObsVector(const ObsVector & other, const bool) {
  ASSERT(other.f90ovec_ != 0);
  ifs_obsvec_clone_f90(&other.f90ovec_, &f90ovec_);
  ASSERT(f90ovec_ != 0);
}
// -----------------------------------------------------------------------------
ObsVector::~ObsVector() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_delete_f90(&f90ovec_);
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_assign_f90(&f90ovec_, &rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator*= (const double & zz) {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_mul_scal_f90(&f90ovec_, zz);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator+= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_add_f90(&f90ovec_, &rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator-= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_sub_f90(&f90ovec_, &rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator*= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_mul_f90(&f90ovec_, &rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator/= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_div_f90(&f90ovec_, &rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
void ObsVector::zero() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_zero_f90(&f90ovec_);
}
// -----------------------------------------------------------------------------
void ObsVector::axpy(const double & zz, const ObsVector & other) {
  ASSERT(f90ovec_ != 0);
  ASSERT(other.f90ovec_ != 0);
  ifs_obsvec_axpy_f90(&f90ovec_, &other.f90ovec_, zz);
}
// -----------------------------------------------------------------------------
void ObsVector::invert() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_invert_f90(&f90ovec_);
}
// -----------------------------------------------------------------------------
void ObsVector::random() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_random_f90(&f90ovec_);
}
// -----------------------------------------------------------------------------
double ObsVector::dot_product_with(const ObsVector & other) const {
  ASSERT(f90ovec_ != 0);
  ASSERT(other.f90ovec_ != 0);
  double zz;
  ifs_obsvec_dotprod_f90(&f90ovec_, &other.f90ovec_, zz);
  return zz;
}
// -----------------------------------------------------------------------------
void ObsVector::minMaxAvg(double & zmin, double & zmax, double & zavg) const {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_minmaxavg_f90(&f90ovec_, zmin, zmax, zavg);
}
// -----------------------------------------------------------------------------
int ObsVector::nobs() const {
  ASSERT(f90ovec_ != 0);
  int nobs;
  ifs_obsvec_nobs_f90(&f90ovec_, nobs);
  return nobs;
}
// -----------------------------------------------------------------------------
}  // namespace ifs
