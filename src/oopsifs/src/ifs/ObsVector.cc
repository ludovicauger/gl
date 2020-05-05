
#include <iostream>
#include <math.h>

#include "eckit/exception/Exceptions.h"
#include "util/Logger.h"
#include "ifs/IfsFortran.h"
#include "ifs/ObsVector.h"
#include "ifs/ObsSpaceODB.h"

using oops::Log;

namespace ifs {
// -----------------------------------------------------------------------------
ObsVector::ObsVector(const ObsSpaceODB & odb): f90ovec_(0), odb_(odb) {
  ifs_obsvec_setup_f90(f90ovec_, odb_.toFortran());
  ASSERT(f90ovec_ != 0);
}
// -----------------------------------------------------------------------------
ObsVector::ObsVector(const ObsVector & other, const bool)
  : f90ovec_(0), odb_(other.odb_) {
  ASSERT(other.f90ovec_ != 0);
  // Always copies
  ifs_obsvec_clone_f90(f90ovec_, other.f90ovec_);
  ASSERT(f90ovec_ != 0);
}
// -----------------------------------------------------------------------------
ObsVector::~ObsVector() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_delete_f90(f90ovec_);
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_assign_f90(f90ovec_, rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator*= (const double & zz) {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_mul_scal_f90(f90ovec_, zz);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator+= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_add_f90(f90ovec_, rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator-= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_sub_f90(f90ovec_, rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator*= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_mul_f90(f90ovec_, rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
ObsVector & ObsVector::operator/= (const ObsVector & rhs) {
  ASSERT(f90ovec_ != 0);
  ASSERT(rhs.f90ovec_ != 0);
  ifs_obsvec_div_f90(f90ovec_, rhs.f90ovec_);
  return *this;
}
// -----------------------------------------------------------------------------
void ObsVector::zero() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_zero_f90(f90ovec_);
}
// -----------------------------------------------------------------------------
void ObsVector::axpy(const double & zz, const ObsVector & other) {
  ASSERT(f90ovec_ != 0);
  ASSERT(other.f90ovec_ != 0);
  ifs_obsvec_axpy_f90(f90ovec_, other.f90ovec_, zz);
}
// -----------------------------------------------------------------------------
void ObsVector::invert() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_invert_f90(f90ovec_);
}
// -----------------------------------------------------------------------------
void ObsVector::random() {
  ASSERT(f90ovec_ != 0);
  ifs_obsvec_random_f90(f90ovec_);
}
// -----------------------------------------------------------------------------
double ObsVector::dot_product_with(const ObsVector & other) const {
  ASSERT(f90ovec_ != 0);
  ASSERT(other.f90ovec_ != 0);
  // Hack: pour comparaison de J au cours de la minim avec CNT0
  double zz;
  ifs_obsvec_dotprod_f90(f90ovec_, other.f90ovec_, zz);
  Log::info() << ":ObsVector:dot_product_with = " << zz << std::endl;
  return zz;
}
// -----------------------------------------------------------------------------
double ObsVector::rms() const {
  ASSERT(f90ovec_ != 0);
  double zz=0.0;
  // Hack: pour comparaison de J au cours de la minim avec CNT0
  //ifs_obsvec_dotprod_f90(f90ovec_, f90ovec_, zz);
  int iobs;
  ifs_obsvec_nobs_f90(f90ovec_, iobs);
  zz = sqrt(zz/iobs);
  return zz;
}
// -----------------------------------------------------------------------------
unsigned int ObsVector::size() const {
  ASSERT(f90ovec_ != 0);
  int iobs;
  ifs_obsvec_nobs_f90(f90ovec_, iobs);
  unsigned int nobs(iobs);
  return nobs;
}
// -----------------------------------------------------------------------------
void ObsVector::print(std::ostream & os) const {
  ASSERT(f90ovec_ != 0);
  double zmin;
  double zmax;
  double zavg;
  ifs_obsvec_minmaxavg_f90(f90ovec_, zmin, zmax, zavg);
  os << " nobs= " << size() << " Min=" << zmin << ", Max=" << zmax << ", Average=" << zavg;
}
// ----------------------------------------------------------------------------
void ObsVector::read(const std::string & col) {
  Log::info() << "ObsVector::read " << col.c_str() << " " <<  col.size()+1 << std::endl;
  ifs_obsvec_read_f90(odb_.toFortran(), f90ovec_, col.c_str(), col.size()+1);
}
// -----------------------------------------------------------------------------
void ObsVector::save(const std::string & col) const {
  ifs_obsvec_write_f90(odb_.toFortran(), f90ovec_, col.c_str(), col.size()+1);
  
}
// -----------------------------------------------------------------------------
}  // namespace ifs
