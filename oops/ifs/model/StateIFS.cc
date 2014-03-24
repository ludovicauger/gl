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

#include "model/StateIFS.h"

#include <string>

#include "logger/Logger.h"
#include "oops/base/NullModelAux.h"
#include "oops/base/Geometry.h"
#include "oops/base/Variables.h"
#include "model/GomsIFS.h"
#include "model/IncrementIFS.h"
#include "model/LocationsIFS.h"
#include "model/FieldsIFS.h"
#include "model/ModelIFS.h"
#include "model/VariablesIFS.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const oops::Geometry & resol, const oops::Variables & vars,
                   const util::DateTime & vt)
  : fields_(), vars_(new oops::Variables(vars))
{
  GeometryIFS geom(resol);
  VariablesIFS variables(*vars_);
  fields_.reset(new FieldsIFS(geom, variables, vt));

  LOG(Trace) << "StateIFS::StateIFS created.";
}
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const oops::Geometry & resol, const util::Config & file)
  : fields_(), vars_()
{
  GeometryIFS geom(resol);
// Should get variables from file. YT
  util::Config modelvars(file, util::ConfigEmpty());
  vars_.reset(new oops::Variables(modelvars));
  VariablesIFS variables(*vars_);
// Should get variables from file. YT
  fields_.reset(new FieldsIFS(geom, variables, util::DateTime()));
  fields_->read(file);

  LOG(Trace) << "StateIFS::StateIFS created and read in.";
}
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const StateIFS & other, const oops::Geometry & resol)
  : fields_(), vars_(new oops::Variables(*other.vars_))
{
  GeometryIFS geom(resol);
  VariablesIFS variables(*vars_);
  fields_.reset(new FieldsIFS(geom, variables, other.validTime()));
  fields_->changeResolution(*other.fields_);
  LOG(Trace) << "StateIFS::StateIFS created by interpolation.";
}
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const StateIFS & other)
  : fields_(new FieldsIFS(*other.fields_)), vars_(new oops::Variables(*other.vars_))
{
  LOG(Trace) << "StateIFS::StateIFS copy-created.";
}
// -----------------------------------------------------------------------------
StateIFS::~StateIFS() {
  LOG(Trace) << "StateIFS::StateIFS destructed";
}
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
StateIFS & StateIFS::operator=(const StateIFS & rhs) {
  *fields_ = *rhs.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
/// Interpolate to observation location
// -----------------------------------------------------------------------------
void StateIFS::interpolate(const LocationsIFS & locs, GomsIFS & cols) const {
  fields_->interpolate(locs, cols);
}
// -----------------------------------------------------------------------------
/// Interactions with Increments
// -----------------------------------------------------------------------------
void StateIFS::diff(const StateIFS & other, FieldsIFS & fld) const {
  fld.diff(*fields_, *other.fields_);
}
// -----------------------------------------------------------------------------
StateIFS & StateIFS::operator+=(const IncrementIFS & dx) {
  ASSERT(this->validTime() == dx.validTime());
  dx.updateFields(*fields_);
  return *this;
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
void StateIFS::read(const util::Config & files) {
  fields_->read(files);
}
// -----------------------------------------------------------------------------
void StateIFS::write(const util::Config & files) const {
  fields_->write(files);
}
// -----------------------------------------------------------------------------
std::ostream & operator<< (std::ostream & outs, const StateIFS & xx) {
  outs << "StateIFS Valid time: " << xx.validTime();
  outs << xx.fields_;
  return outs;
}
// -----------------------------------------------------------------------------
/// Run forecast TL and AD
// -----------------------------------------------------------------------------
void StateIFS::init(const ModelIFS & model) {
  model.init(*fields_);
}
// -----------------------------------------------------------------------------
void StateIFS::step(const ModelIFS & model, const oops::NullModelAux & merr) {
  model.step(*fields_, merr);
  fields_->timeUpdate(model.timestep());
}
// -----------------------------------------------------------------------------
F90traj * StateIFS::saveTrajectory(const ModelIFS & model) {
  F90traj * ftraj = model.stepTraj(*fields_);
  return ftraj;
}
// -----------------------------------------------------------------------------
/// For accumulator
// -----------------------------------------------------------------------------
void StateIFS::zero() {
  fields_->zero();
}
// -----------------------------------------------------------------------------
void StateIFS::accumul(const double & zz, const StateIFS & xx) {
  fields_->axpy(zz, *xx.fields_);
}
// -----------------------------------------------------------------------------
// Reverse axpy
void StateIFS::xpay(const double & zz, FieldsIFS & xx) const {
  xx.axpy(zz, *fields_);
}
// -----------------------------------------------------------------------------


}  // namespace oops
