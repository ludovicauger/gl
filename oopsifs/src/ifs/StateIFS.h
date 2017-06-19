#ifndef IFS_IFSSTATE_H_
#define IFS_IFSSTATE_H_

#include <string>

#include <boost/scoped_ptr.hpp>

#include "ifs/FieldsIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class GeometryIFS;
  class GomsIFS;
  class IncrementIFS;
  class LocationsIFS;
  class ModelIFS;
  class ModelBias;
  class VariablesIFS;

/// IFS model state
/*!
 * A State contains everything that is needed to propagate the state
 * forward in time.
 */

// -----------------------------------------------------------------------------
class StateIFS : private util::ObjectCounter<StateIFS> {
 public:
  static const std::string classname() {return "ifs::StateIFS";}

/// Constructor, destructor
  StateIFS(const GeometryIFS &, const VariablesIFS &, const util::DateTime &, ModelIFS &);
  //StateIFS(const GeometryIFS &, const eckit::Configuration &);  the original one
  StateIFS(const GeometryIFS &, const eckit::Configuration &, const ModelIFS &);
  //  StateIFS(const GeometryIFS &, const StateIFS &);
  StateIFS(const GeometryIFS &, StateIFS &);  // removal of const, try to put back later
  StateIFS(const StateIFS &);
  virtual ~StateIFS();
  StateIFS & operator=(const StateIFS &);

/// Interpolate to observation location
  void interpolate(const LocationsIFS &, GomsIFS &) const;

/// Interpolate full fields
  void changeResolution(const StateIFS &);

/// Interactions with Increment
  StateIFS & operator+=(const IncrementIFS &);

/// I/O and diagnostics
  void read(const eckit::Configuration &);
  void write(const eckit::Configuration &) const;
  double norm() const {return fields_->norm();}
  util::DateTime & validTime() {return time_;}
  const util::DateTime & validTime() const {return time_;}
  util::DateTime & refTime() {return reftime_;}
  const util::DateTime & refTime() const {return reftime_;}
  friend std::ostream & operator<< (std::ostream & os, const StateIFS & xx) {
    xx.print(os); return os;
  }


/// Access to data
  const FieldsIFS & getFields() const {return *fields_;}
  FieldsIFS & getFields_nonconst() {return *fields_;}
  const int & toFortran() const {return fields_->toFortran();}
  boost::shared_ptr<const GeometryIFS> geometry() const {
    return fields_->geometry();
  }
    
  ModelIFS & model() {
    return (fields_->model());
  }
  const ModelIFS & model() const {
    return (fields_->model());
  }
  /*
  boost::shared_ptr<ModelIFS> model() {
    return fields_->model();
  }
  */

 private:
  void print(std::ostream &) const;
  boost::scoped_ptr<FieldsIFS> fields_;
  boost::scoped_ptr<VariablesIFS> vars_;
  util::DateTime reftime_;
  util::DateTime time_;
};
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // IFS_IFSSTATE_H_
