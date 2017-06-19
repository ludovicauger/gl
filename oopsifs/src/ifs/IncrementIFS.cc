
#include "ifs/IncrementIFS.h"

#include <string>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/FieldsIFS.h"
#include "ifs/GeometryIFS.h"
#include "ifs/GomsIFS.h"
#include "ifs/LinearModelIFS.h"
#include "ifs/LocationsIFS.h"
#include "ifs/ModelBiasIncrement.h"
#include "ifs/StateIFS.h"
#include "ifs/VariablesIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const GeometryIFS & resol, const VariablesIFS & vars,
                           const util::DateTime & vt, ModelIFS & model)
  : vars_(vars), fields_(resol, vars_, model), reftime_(vt), time_(vt)
{
  fields_.zero();
  Log::trace() << "IncrementIFS constructed." << std::endl;
}
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const GeometryIFS & resol, const VariablesIFS & vars,
                           const util::DateTime & vt)
  : vars_(vars), fields_(resol, vars_) , reftime_(vt), time_(vt)
{
  //fields_.zero();
  Log::trace() << "IncrementIFS dummy constructed." << std::endl;
}
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const GeometryIFS & resol, IncrementIFS & other)
  : vars_(other.vars_), fields_(resol, vars_, other.model()),
    reftime_(other.reftime_), time_(other.time_)
{
  fields_.changeResolution(other.fields_);
  Log::trace() << "IncrementIFS::IncrementIFS created by interpolation." << std::endl;
}
// -----------------------------------------------------------------------------
IncrementIFS::IncrementIFS(const IncrementIFS & other, const bool copy)
  : vars_(other.vars_), fields_(other.fields_, copy),
    reftime_(other.reftime_), time_(other.time_)
{
  Log::trace() << "IncrementIFS copy-created." << std::endl;
}
// -----------------------------------------------------------------------------
IncrementIFS::~IncrementIFS() {
  Log::trace() << "IncrementIFS destructed" << std::endl;
}
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
void IncrementIFS::diff(const StateIFS & x1, const StateIFS & x2) {
  ASSERT(this->validTime() == x1.validTime());
  ASSERT(this->validTime() == x2.validTime());
  fields_.diff(x1.getFields(), x2.getFields());
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator=(const IncrementIFS & rhs) {
  fields_ = rhs.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator+=(const IncrementIFS & dx) {
  ASSERT(this->validTime() == dx.validTime());
  fields_ += dx.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator-=(const IncrementIFS & dx) {
  ASSERT(this->validTime() == dx.validTime());
  fields_ -= dx.fields_;
  return *this;
}
// -----------------------------------------------------------------------------
IncrementIFS & IncrementIFS::operator*=(const double & zz) {
  fields_ *= zz;
  return *this;
}
// -----------------------------------------------------------------------------
void IncrementIFS::zero() {
  fields_.zero();
}
// -----------------------------------------------------------------------------
void IncrementIFS::zero(const util::DateTime & vt) {
  fields_.zero();
//  reftime_ = vt;
  time_ = vt;
}
// -----------------------------------------------------------------------------
void IncrementIFS::axpy(const double & zz, const IncrementIFS & dx,
                        const bool check) {
  ASSERT(!check || this->validTime() == dx.validTime());
  fields_.axpy(zz, dx.fields_);
}
// -----------------------------------------------------------------------------
double IncrementIFS::dot_product_with(const IncrementIFS & other) const {
  return dot_product(fields_, other.fields_);
}
// -----------------------------------------------------------------------------
void IncrementIFS::schur_product_with(const IncrementIFS & other) {
  fields_.schur_product_with(other.fields_);
}
// -----------------------------------------------------------------------------
void IncrementIFS::accumul(const double & zz, const StateIFS & xx) {
  fields_.axpy(zz, xx.getFields());
}
// -----------------------------------------------------------------------------
/// Interpolate to observation location
// -----------------------------------------------------------------------------
void IncrementIFS::interpolateTL(const LocationsIFS & locs, GomsIFS & cols) const {
  fields_.interpolateTL(locs, cols);
}
// -----------------------------------------------------------------------------
void IncrementIFS::interpolateAD(const LocationsIFS & locs, const GomsIFS & cols) {
  fields_.interpolateAD(locs, cols);
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
void IncrementIFS::read(const eckit::Configuration & files) {
  util::Duration step(0);
  fields_.read(files, reftime_, step);
  time_ = reftime_ + step;
}
// -----------------------------------------------------------------------------
void IncrementIFS::write(const eckit::Configuration & files) const {
  util::Duration step(time_ - reftime_);
  fields_.write(files, reftime_, step);
}
// -----------------------------------------------------------------------------
void IncrementIFS::print(std::ostream & os) const {
  os << std::endl << "Valid time: " << time_;
  os << fields_;
}
// -----------------------------------------------------------------------------
}  // namespace ifs
