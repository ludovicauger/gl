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

#include "model/FieldsIFS.h"

#include <iostream>
#include <map>
#include <math.h>
#include <string>

#include "logger/Logger.h"
#include "model/IfsFortran.h"
#include "model/GeometryIFS.h"
#include "model/LocationsIFS.h"
#include "model/VariablesIFS.h"
#include "model/GomsIFS.h"
#include "util/Config.h"
#include "util/DateTime.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
FieldsIFS::FieldsIFS(const GeometryIFS & geom, const VariablesIFS & vars,
                     const util::DateTime & time)
  : geom_(new GeometryIFS(geom)), vars_(new VariablesIFS(vars)), time_(time)
{
  ifs_field_create_f90(&flds_, geom_->toFortran(), vars_->toFortran());
}
// -----------------------------------------------------------------------------
FieldsIFS::FieldsIFS(const FieldsIFS & other, const bool copyFields)
  : geom_(other.geom_), vars_(other.vars_), time_(other.time_)
{
  ifs_field_create_f90(&flds_, geom_->toFortran(), vars_->toFortran());
  if (copyFields)  {
    ifs_field_copy_f90(&flds_, &other.flds_);
  }
}
// -----------------------------------------------------------------------------
FieldsIFS::~FieldsIFS() {
  ifs_field_delete_f90(&flds_);
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator=(const FieldsIFS & rhs) {
  ifs_field_copy_f90(&flds_, &rhs.flds_);
  time_ = rhs.time_;
  return *this;
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator+=(const FieldsIFS & rhs) {
  ifs_field_self_add_f90(&flds_, &rhs.flds_);
  return *this;
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator-=(const FieldsIFS & rhs) {
  ifs_field_self_sub_f90(&flds_, &rhs.flds_);
  return *this;
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator*=(const double & zz) {
  ifs_field_self_mul_f90(&flds_, zz);
  return *this;
}
// -----------------------------------------------------------------------------
void FieldsIFS::zero() {
  ifs_field_zero_f90(&flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::zero(const util::DateTime & time) {
  ifs_field_zero_f90(&flds_);
  time_ = time;
}
// -----------------------------------------------------------------------------
void FieldsIFS::axpy(const double & zz, const FieldsIFS & rhs) {
  ifs_field_axpy_f90(&flds_, zz, &rhs.flds_);
}
// -----------------------------------------------------------------------------
double FieldsIFS::dot_product_with(const FieldsIFS & other) const {
  double zz;
  ifs_field_dot_prod_f90(&flds_, &other.flds_, zz);
  return zz;
}
// -----------------------------------------------------------------------------
void FieldsIFS::schur_product_with(const FieldsIFS & other) {
  ifs_field_schur_prod_f90(&flds_, &other.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::interpolate(const LocationsIFS & locs, GomsIFS & gom) const {
  ifs_field_interp_f90(&flds_, locs.toFortran(), gom.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::interpolateTL(const LocationsIFS & locs, GomsIFS & gom) const {
  ifs_field_interp_tl_f90(&flds_, locs.toFortran(), gom.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::interpolateAD(const LocationsIFS & locs, const GomsIFS & gom) {
  ifs_field_interp_ad_f90(&flds_, locs.toFortran(), gom.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::changeResolution(const FieldsIFS & rhs) {
  ifs_field_change_resol_f90(&flds_, &rhs.flds_);
  time_ = rhs.time_;
}
// -----------------------------------------------------------------------------
void FieldsIFS::add(const FieldsIFS & rhs) {
  ifs_field_add_incr_f90(&flds_, &rhs.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::diff(const FieldsIFS & x1, const FieldsIFS & x2) {
  ifs_field_diff_incr_f90(&flds_, &x1.flds_, &x2.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::read(const util::Config & config) {
  const util::Config * conf = &config;
  util::DateTime * dtp = &time_;
  ifs_field_read_file_f90(&flds_, &conf, &dtp);
}
// -----------------------------------------------------------------------------
void FieldsIFS::write(const util::Config & config) const {
  const util::Config * conf = &config;
  const util::DateTime * dtp = &time_;
  ifs_field_write_file_f90(&flds_, &conf, &dtp);
}
// -----------------------------------------------------------------------------
std::ostream & operator<< (std::ostream & outs, const FieldsIFS & xx) {
  const std::string sgrep = "FieldsIFS";
//YT Should pass the ostream to fortran, and fortran writes to that but
//YT this requires iso_c_binding
  ifs_field_gpnorm_f90(&xx.flds_, sgrep.size(), sgrep.c_str() );
  LOG(Warning) << "operator<< for FieldsIFS not implemented yet.";
  return outs;
}
// -----------------------------------------------------------------------------
}  // namespace ifs
