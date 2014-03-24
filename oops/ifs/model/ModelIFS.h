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

#ifndef IFS_MODEL_IFSMODEL_H_
#define IFS_MODEL_IFSMODEL_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "oops/base/Geometry.h"
#include "oops/base/Variables.h"
#include "model/IfsFortran.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace oops {
  class NullModelAux;
}

namespace util {
  class Config;
}

namespace ifs {
  class FieldsIFS;

/*!
 *  IFS nonlinear model definition and configuration parameters.
 */
/// IFS model definition.

class ModelIFS: private boost::noncopyable, private util::ObjectCounter<ModelIFS> {
 public:
  static const std::string classname() {return "ifs::ModelIFS";}

  ModelIFS(const oops::Geometry &, const util::Config &);
  ~ModelIFS();

/// Prepare model integration
  void init(FieldsIFS &) const;

/// Model integration
  void step(FieldsIFS &, const oops::NullModelAux &) const;
  F90traj * stepTraj(FieldsIFS &) const;

/// Other utilities
  const util::Duration & timestep() const {return tstep_;}
  const oops::Geometry & resolution() const {return geom_;}
  const oops::Variables & variables() const {return *vars_;}

 private:
  F90conf * ifsConfig_;
  util::Duration tstep_;
  const oops::Geometry geom_;
  boost::scoped_ptr<const oops::Variables> vars_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_MODEL_IFSMODEL_H_
