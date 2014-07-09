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

#ifndef IFS_MODEL_IFSSTATE_H_
#define IFS_MODEL_IFSSTATE_H_

#include <string>

#include <boost/scoped_ptr.hpp>

#include "oops/base/Variables.h"
#include "model/FieldsIFS.h"
#include "util/DateTime.h"
#include "util/ObjectCounter.h"

namespace util {
  class Config;
}

namespace ifs {
  class GeometryIFS;
  class GomsIFS;
  class IncrementIFS;
  class LocationsIFS;
  class ModelIFS;
  class ModelBias;
  class F90traj;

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
  StateIFS(const GeometryIFS &, const oops::Variables &, const util::DateTime &);
  StateIFS(const GeometryIFS &, const util::Config &);
  StateIFS(const StateIFS &, const GeometryIFS &);
  StateIFS(const StateIFS &);
  virtual ~StateIFS();
  StateIFS & operator=(const StateIFS &);

/// Interpolate to observation location
  void interpolate(const LocationsIFS &, GomsIFS &) const;

/// Interactions with Increment
  StateIFS & operator+=(const IncrementIFS &);
  void diff(const StateIFS &, FieldsIFS &) const;
  void xpay(const double &, FieldsIFS &) const;

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< (std::ostream &, const StateIFS &);
  const util::DateTime validTime() const {return fields_->time();}
  const oops::Variables & variables() const {return *vars_;}

/// Set trajectory
  F90traj * saveTrajectory(const ModelIFS &);

/// Access to data... Could we do without that?
// Only used inside error covariance matrices
  FieldsIFS & getFields() {return *fields_;}
  const FieldsIFS & getFields() const {return *fields_;}

 protected:
  void init(const ModelIFS &);
  void step(const ModelIFS &, const ModelBias &);

  void zero();
  void accumul(const double &, const StateIFS &);

 private:
  boost::scoped_ptr<FieldsIFS> fields_;
  boost::scoped_ptr<oops::Variables> vars_;
};
// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const StateIFS &);

}  // namespace oops

#endif  // IFS_MODEL_IFSSTATE_H_
