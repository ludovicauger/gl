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

#include "model/IncrementIFS.h"

#include <string>

#include "logger/Logger.h"
#include "oops/base/NullModelAux.h"
#include "oops/base/Geometry.h"
#include "oops/base/Variables.h"
#include "model/FieldsIFS.h"
#include "model/GeometryIFS.h"
#include "model/GomsIFS.h"
#include "model/LocationsIFS.h"
#include "model/StateIFS.h"
#include "model/LinearModelIFS.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const oops::Geometry & resol, const oops::Variables & vars,
                           const util::DateTime & vt)
  : fields_(), vars_(new oops::Variables(vars))
{
  GeometryIFS geom(resol);
  VariablesIFS variables(vars);
  fields_.reset(new FieldsIFS(geom, variables, vt));
  fields_->zero();
  LOG(Trace) << "IncrementIFS constructed.";
}
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const IncrementIFS & other, const oops::Geometry & resol)
  : fields_(), vars_(new oops::Variables(*other.vars_))
{
  GeometryIFS geom(resol);
  VariablesIFS variables(*vars_);
  fields_.reset(new FieldsIFS(geom, variables, other.validTime()));
  fields_->changeResolution(*other.fields_);
  LOG(Trace) << "StateIFS::StateIFS created by interpolation.";
}
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const IncrementIFS & other)
  : fields_(new FieldsIFS(*other.fields_)), vars_(new oops::Variables(*other.vars_))
{
  LOG(Trace) << "IncrementIFS copy-created.";
}
// -----------------------------------------------------------------------------
IncrementIFS::~IncrementIFS() {
  LOG(Trace) << "IncrementIFS destructed";
}
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
void IncrementIFS::diff(const StateIFS & x1, const StateIFS & x2) {
  ASSERT(this->validTime() == x1.validTime());
  ASSERT(this->validTime() == x2.validTime());
  x1.diff(x2, *fields_);
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator=(const IncrementIFS & rhs) {
  *fields_ = *rhs.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator+=(const IncrementIFS & dx) {
  ASSERT(this->validTime() == dx.validTime());
  *fields_ += *dx.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator-=(const IncrementIFS & dx) {
  ASSERT(this->validTime() == dx.validTime());
  *fields_ -= *dx.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator*=(const double & zz) {
  *fields_ *= zz;
  return *this;
}
// -----------------------------------------------------------------------------
void IncrementIFS::zero(const util::Duration & shift) {
  fields_->zero(shift);
}
// -----------------------------------------------------------------------------
void IncrementIFS::axpy(const double & zz, const IncrementIFS & dx,
                        const bool check) {
  ASSERT(!check || this->validTime() == dx.validTime());
  fields_->axpy(zz, *dx.fields_);
}
// -----------------------------------------------------------------------------
double IncrementIFS::dot_product_with(const IncrementIFS & other) const {
  return dot_product(*fields_, *other.fields_);
}
// -----------------------------------------------------------------------------
void IncrementIFS::schur_product_with(const IncrementIFS & other) {
  fields_->schur_product_with(*other.fields_);
}
// -----------------------------------------------------------------------------
void IncrementIFS::accumul(const double & zz, const StateIFS & xx) {
  xx.xpay(zz, *fields_);
}
// -----------------------------------------------------------------------------
/// Interactions with State
// -----------------------------------------------------------------------------
void IncrementIFS::updateFields(FieldsIFS & fld) const {
  fld.add(*fields_);  // Not += because only some fields in increment
}
// -----------------------------------------------------------------------------
/// Run forecast TL and AD
// -----------------------------------------------------------------------------
void IncrementIFS::initTL(const LinearModelIFS & tlm) {
  tlm.initTL(*fields_);
}
// -----------------------------------------------------------------------------
void IncrementIFS::initAD(const LinearModelIFS & tlm) {
  tlm.initAD(*fields_);
}
// -----------------------------------------------------------------------------
void IncrementIFS::stepTL(const LinearModelIFS & tlm, const oops::NullModelAux & merr) {
  tlm.stepTL(*fields_, merr);
  fields_->timeUpdate(tlm.timestep());
}
// -----------------------------------------------------------------------------
void IncrementIFS::stepAD(const LinearModelIFS & tlm, oops::NullModelAux & merr) {
  fields_->timeUpdate(-tlm.timestep());
  tlm.stepAD(*fields_, merr);
}
// -----------------------------------------------------------------------------
/// Interpolate to observation location
// -----------------------------------------------------------------------------
void IncrementIFS::interpolateTL(const LocationsIFS & locs, GomsIFS & cols) const {
  fields_->interpolateTL(locs, cols);
}
// -----------------------------------------------------------------------------
void IncrementIFS::interpolateAD(const LocationsIFS & locs, const GomsIFS & cols) {
  fields_->interpolateAD(locs, cols);
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
void IncrementIFS::read(const util::Config & files) {
  fields_->read(files);
}
// -----------------------------------------------------------------------------
void IncrementIFS::write(const util::Config & files) const {
  fields_->write(files);
}
// -----------------------------------------------------------------------------
std::ostream & operator<< (std::ostream & outs, const IncrementIFS & xx) {
  outs << "\n Valid time: " << xx.validTime() << "\n";
  outs << *xx.fields_;
  return outs;
}
// -----------------------------------------------------------------------------

}  // namespace ifs
