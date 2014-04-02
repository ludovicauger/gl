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

#ifndef IFS_MODEL_IFSTLM_H_
#define IFS_MODEL_IFSTLM_H_

#include <map>
#include <string>

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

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
  class ModelIFS;
  class StateIFS;

// -----------------------------------------------------------------------------
/// IFS linear model definition.
/*!
 *  IFS linear model definition and configuration parameters.
 */

class LinearModelIFS : private boost::noncopyable,
                       private util::ObjectCounter<LinearModelIFS> {
 public:
  static const std::string classname() {return "ifs::LinearModelIFS";}

  LinearModelIFS(const oops::Geometry &, const util::Config &,
                 boost::shared_ptr<const ModelIFS>);
  ~LinearModelIFS();

/// Model trajectory computation
  void setTrajectory(const StateIFS &);

/// Prepare model integration
  void initTL(FieldsIFS &) const;
  void initAD(FieldsIFS &) const;

/// Model integration
  void stepTL(FieldsIFS &, const oops::NullModelAux &) const;
  void stepAD(FieldsIFS &, oops::NullModelAux &) const;

/// Other utilities
  const util::Duration & timestep() const {return tstep_;}
  const oops::Geometry & resolution() const {return resol_;}
  const oops::Variables & variables() const {return *vars_;}
  friend std::ostream & operator<<(std::ostream &, const LinearModelIFS &);

 private:
  typedef std::map< util::DateTime, F90traj * >::iterator trajIter;
  typedef std::map< util::DateTime, F90traj * >::const_iterator trajICst;

// Data
  F90conf * ifsConfig_;
  util::Duration tstep_;
  const oops::Geometry resol_;
  boost::scoped_ptr<const oops::Variables> vars_;
  std::map< util::DateTime, F90traj * > traj_;
  boost::shared_ptr<const ModelIFS> lrmodel_;
};
// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_MODEL_IFSTLM_H_
