
#include "ifs/FieldsIFS.h"

#include <iostream>
#include <map>
#include <math.h>
#include <string>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/IfsFortran.h"
#include "ifs/GeometryIFS.h"
#include "ifs/ModelIFS.h"
#include "ifs/LocationsIFS.h"
#include "ifs/VariablesIFS.h"
#include "ifs/GomsIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
  FieldsIFS::FieldsIFS(const GeometryIFS & geom, const VariablesIFS & vars, const ModelIFS & model)
    : geom_(new GeometryIFS(geom)), vars_(new VariablesIFS(vars)) , model_(new ModelIFS(model) ),linmodel_()
{
  //model_ = & model;
  ifs_field_create_f90(flds_, geom_->toFortran(), vars_->toFortran(), model_->toFortran());
}
// -----------------------------------------------------------------------------
  FieldsIFS::FieldsIFS(const GeometryIFS & geom, const VariablesIFS & vars, const LinearModelIFS & linmodel)
    : geom_(new GeometryIFS(geom)), vars_(new VariablesIFS(vars)) , linmodel_(new LinearModelIFS(linmodel) ),model_()
{
  //model_ = & model;
  ifs_field_create_f90(flds_, geom_->toFortran(), vars_->toFortran(), linmodel_->toFortran());
}
// -----------------------------------------------------------------------------
  FieldsIFS::FieldsIFS(const GeometryIFS & geom, const VariablesIFS & vars)
    : geom_(new GeometryIFS(geom)), vars_(new VariablesIFS(vars)), model_()
{
  //model_ = NULL;
  // pass -999 as the model_.toFortran() for an increment
  ifs_field_create_f90(flds_, geom_->toFortran(), vars_->toFortran(), -999);
}
// -----------------------------------------------------------------------------
FieldsIFS::FieldsIFS(const FieldsIFS & other, const bool copyFields)
  : geom_(other.geom_), vars_(other.vars_) //, model_(new ModelIFS(*other.model_))  //, model_(other.model_)
{
  //model_ = other.model_;
  if (other.model_) {
    other.model_->check_contents("FieldIFS copy-cons after inherited new model, other.model_ : ");
    model_.reset(new ModelIFS(*other.model_));
    ifs_field_create_f90(flds_, geom_->toFortran(), vars_->toFortran(), model_->toFortran());
    other.model_->check_contents("FieldIFS copy-cons after ifs_field_create, other.model_ : ");}
  else {
    ifs_field_create_f90(flds_, geom_->toFortran(), vars_->toFortran(),-999);
  }
  if (copyFields)  {
    ifs_field_copy_f90(flds_, other.flds_);
    //other.model_->check_contents("FieldIFS copy-cons after ifs_field_copy, other.model_ : ");
  }
  //other.model_->check_contents("FieldIFS copy-cons after ifs_field_create_f90 , other.model_ : ");
  Log::info() << "FieldsIFS copy-constructed" << std::endl;
}
// -----------------------------------------------------------------------------
FieldsIFS::~FieldsIFS() {
  ifs_field_delete_f90(flds_);
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator=(const FieldsIFS & rhs) {
  ifs_field_copy_f90(flds_, rhs.flds_);
  return *this;
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator+=(const FieldsIFS & rhs) {
  ifs_field_self_add_f90(flds_, rhs.flds_);
  return *this;
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator-=(const FieldsIFS & rhs) {
  ifs_field_self_sub_f90(flds_, rhs.flds_);
  return *this;
}
// -----------------------------------------------------------------------------
FieldsIFS & FieldsIFS::operator*=(const double & zz) {
  ifs_field_self_mul_f90(flds_, zz);
  return *this;
}
// -----------------------------------------------------------------------------
void FieldsIFS::zero() {
  ifs_field_zero_f90(flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::axpy(const double & zz, const FieldsIFS & rhs) {
  ifs_field_axpy_f90(flds_, zz, rhs.flds_);
}
// -----------------------------------------------------------------------------
double FieldsIFS::dot_product_with(const FieldsIFS & other) const {
  double zz;
  ifs_field_dot_prod_f90(flds_, other.flds_, zz);
  return zz;
}
// -----------------------------------------------------------------------------
void FieldsIFS::schur_product_with(const FieldsIFS & other) {
  ifs_field_schur_prod_f90(flds_, other.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::interpolate(const LocationsIFS & locs, GomsIFS & gom) const {
  ifs_field_interp_f90(flds_, locs.toFortran(), gom.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::interpolateTL(const LocationsIFS & locs, GomsIFS & gom) const {
  ifs_field_interp_tl_f90(flds_, locs.toFortran(), gom.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::interpolateAD(const LocationsIFS & locs, const GomsIFS & gom) {
  ifs_field_interp_ad_f90(flds_, locs.toFortran(), gom.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::changeResolution(const FieldsIFS & rhs) {
  ifs_field_change_resol_f90(flds_, rhs.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::add(const FieldsIFS & rhs) {
  ifs_field_add_incr_f90(flds_, rhs.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::diff(const FieldsIFS & x1, const FieldsIFS & x2) {
  ifs_field_diff_incr_f90(flds_, x1.flds_, x2.flds_);
}
// -----------------------------------------------------------------------------
void FieldsIFS::read(const eckit::Configuration & config,
                     util::DateTime & time, util::Duration & step) {
  const eckit::Configuration * conf = &config;
  int64_t secs;
  util::DateTime * pt = &time;
  ifs_field_read_file_f90(flds_, &conf, &pt, secs);
  step = util::Duration(secs);
}
// -----------------------------------------------------------------------------
//void FieldsIFS::setModel(const int mod ) const {
void FieldsIFS::setModel(const ModelIFS & mod ) {
  //  model_.reset( new ModelIFS(mod) );
  model_.reset( new ModelIFS(mod) );
  ifs_field_set_model_f90(flds_, mod.toFortran());
}
// -----------------------------------------------------------------------------
//void FieldsIFS::setModel(const int mod ) const {
void FieldsIFS::setModel(const LinearModelIFS & mod ) {
  //  model_.reset( new ModelIFS(mod) );
  linmodel_.reset( new LinearModelIFS(mod) );
  ifs_field_set_model_f90(flds_, mod.toFortran());
}
// -----------------------------------------------------------------------------
void FieldsIFS::write(const eckit::Configuration & config,
                      const util::DateTime & time, const util::Duration & step) const {
  const eckit::Configuration * conf = &config;
  const util::DateTime * pt = &time;
  ifs_field_write_file_f90(flds_, &conf, &pt, step.toSeconds());
}
// -----------------------------------------------------------------------------
double FieldsIFS::norm() const {
  double zz = 0.0;
  //** THIS NEEDS TO BE IMPLEMENTED **//
  return zz;
}
// -----------------------------------------------------------------------------
void FieldsIFS::print(std::ostream & os) const {
//YT Should pass the ostream to fortran, and fortran writes to that but
//YT this requires iso_c_binding
  const std::string sgrep = "FieldsIFS";
  Log::info() << "FieldsIFS::print calls GPNORM" << std::endl;
  ifs_field_gpnorm_f90(flds_, sgrep.size()+1, sgrep.c_str() );
}
// -----------------------------------------------------------------------------
}  // namespace ifs
