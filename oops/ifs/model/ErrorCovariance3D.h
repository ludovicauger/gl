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

#ifndef IFS_MODEL_IFS3DERRORCOVARIANCE_H_
#define IFS_MODEL_IFS3DERRORCOVARIANCE_H_

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "model/IfsFortran.h"
#include "model/IfsTraits.h"
#include "oops/base/Geometry.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/base/Variables.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace ifs {
  class IncrementIFS;
  class StateIFS;

// -----------------------------------------------------------------------------
/// Background error covariance matrix for IFS model.

class ErrorCovariance3D : public oops::ModelSpaceCovarianceBase<IfsTraits>,
                          private boost::noncopyable,
                          private util::ObjectCounter<ErrorCovariance3D> {
 public:
  static const std::string classname() {return "ifs::ErrorCovariance3D";}

  ErrorCovariance3D(const oops::Geometry &, const util::Config &);
  ~ErrorCovariance3D();

  void linearize(const StateIFS &, const oops::Geometry &);

  void mult(const IncrementIFS &, IncrementIFS &) const;
  void inv_mult(const IncrementIFS &, IncrementIFS &) const;

  void randomize(IncrementIFS &) const;

  IncrementIFS * newIncrement() const {
    return new IncrementIFS(*geom_, *ctrlvars_, time_);
  }

 private:
  F90bmat * ftnSelf_;
  boost::scoped_ptr<const oops::Geometry> geom_;
  boost::scoped_ptr<const oops::Variables> ctrlvars_;
  util::DateTime time_;
};

}  // namespace ifs
#endif  // IFS_MODEL_IFS3DERRORCOVARIANCE_H_
