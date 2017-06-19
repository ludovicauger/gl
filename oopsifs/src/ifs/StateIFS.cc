
#include "ifs/StateIFS.h"

#include <string>

#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"

#include "ifs/GeometryIFS.h"
#include "ifs/GomsIFS.h"
#include "ifs/IncrementIFS.h"
#include "ifs/LocationsIFS.h"
#include "ifs/FieldsIFS.h"
#include "ifs/ModelIFS.h"
#include "ifs/VariablesIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const GeometryIFS & resol, const VariablesIFS & vars,
                   const util::DateTime & vt, ModelIFS & model)
  : fields_(new FieldsIFS(resol, vars, model)),
    vars_(new VariablesIFS(vars)),
    reftime_(vt), time_(vt)
{
  Log::trace() << "StateIFS::StateIFS created." << std::endl;
}
  /*
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const GeometryIFS & resol, const eckit::Configuration & file)  // the original version
  : fields_(), vars_(), reftime_(), time_()
{
// Should get variables from file. YT
  vars_.reset(new VariablesIFS(file));
// Should get variables from file. YT

  fields_.reset(new FieldsIFS(resol, *vars_));
  util::Duration step(0);
  fields_->read(file, reftime_, step);
  time_ = reftime_ + step;

  Log::trace() << "StateIFS::StateIFS created and read in." << std::endl;
}
  */
// -----------------------------------------------------------------------------
  StateIFS::StateIFS(const GeometryIFS & resol, const eckit::Configuration & file, const ModelIFS & model)
  : fields_(), vars_(), reftime_(), time_()
{
// Should get variables from file. YT
  vars_.reset(new VariablesIFS(file));
// Should get variables from file. YT

  fields_.reset(new FieldsIFS(resol, *vars_, model));
  util::Duration step(0);
  fields_->read(file, reftime_, step);
  time_ = reftime_ + step;

  Log::trace() << "StateIFS::StateIFS created and read in." << std::endl;
}
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const GeometryIFS & resol, StateIFS & other)
//  : fields_(new FieldsIFS(resol, *other.vars_, *other.model())),
  : fields_(new FieldsIFS(resol, *other.vars_, other.model())),
    vars_(new VariablesIFS(*other.vars_)),
    reftime_(other.reftime_), time_(other.time_)
{
  fields_->changeResolution(*other.fields_);
  Log::trace() << "StateIFS::StateIFS created by interpolation." << std::endl;
}
// -----------------------------------------------------------------------------
StateIFS::StateIFS(const StateIFS & other)
  : fields_(new FieldsIFS(*other.fields_)), vars_(new VariablesIFS(*other.vars_)),
    reftime_(other.reftime_), time_(other.time_)
{
  Log::info() << "StateIFS::StateIFS copy-created." << std::endl;
  other.model().check_contents("StateIFS other model in incoming state after StateIFS copy :");
}
// -----------------------------------------------------------------------------
StateIFS::~StateIFS() {
  Log::trace() << "StateIFS::StateIFS destructed" << std::endl;
}
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
StateIFS & StateIFS::operator=(const StateIFS & rhs) {
  *fields_ = *rhs.fields_;
  reftime_ = rhs.reftime_;
  time_ = rhs.time_;
  return *this;
}
// -----------------------------------------------------------------------------
/// Interpolate to observation location
// -----------------------------------------------------------------------------
void StateIFS::interpolate(const LocationsIFS & locs, GomsIFS & cols) const {
  fields_->interpolate(locs, cols);
}
// -----------------------------------------------------------------------------
/// Interpolate full fields             
// -----------------------------------------------------------------------------
void StateIFS::changeResolution(const StateIFS & other) {
  fields_->changeResolution(*other.fields_);
  Log::trace() << "StateIFS::changeResolution " << std::endl;
}
// -----------------------------------------------------------------------------
/// Interactions with Increments
// -----------------------------------------------------------------------------
StateIFS & StateIFS::operator+=(const IncrementIFS & dx) {
  ASSERT(this->validTime() == dx.validTime());
  fields_->add(dx.getFields());
  return *this;
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
void StateIFS::read(const eckit::Configuration & files) {
  util::Duration step(0);
  fields_->read(files, reftime_, step);
  time_ = reftime_ + step;
}
// -----------------------------------------------------------------------------
void StateIFS::write(const eckit::Configuration & files) const {
  util::Duration step(time_ - reftime_);
  fields_->write(files, reftime_, step);
}
// -----------------------------------------------------------------------------
void StateIFS::print(std::ostream & os) const {
  // Changed to use logger, ignores os /MH
  Log::info() << "StateIFS Valid time: " << time_ << std::endl  << *fields_ ;
  //  os << *fields_;
}
// -----------------------------------------------------------------------------

}  // namespace oops
