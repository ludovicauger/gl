#ifndef IFS_IFS3DERRORCOVARIANCE_H_
#define IFS_IFS3DERRORCOVARIANCE_H_

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "ifs/GeometryIFS.h"
#include "ifs/IfsFortran.h"
#include "ifs/VariablesIFS.h"

#include "util/DateTime.h"
#include "util/ObjectCounter.h"
#include "eckit/config/LocalConfiguration.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace ifs {
  class IncrementIFS;
  class StateIFS;

// -----------------------------------------------------------------------------
/// Background error covariance matrix for IFS model.

class ErrorCovariance3D : private boost::noncopyable,
                          private util::ObjectCounter<ErrorCovariance3D> {
 public:
  static const std::string classname() {return "ifs::ErrorCovariance3D";}

  ErrorCovariance3D(const GeometryIFS &, const VariablesIFS &,
                    const eckit::Configuration &, const StateIFS &);
  ~ErrorCovariance3D();

  void linearize(const StateIFS &, const GeometryIFS &);
  void multiply(const IncrementIFS &, IncrementIFS &) const;
  void inverseMultiply(const IncrementIFS &, IncrementIFS &) const;
  void randomize(IncrementIFS &) const;

  friend std::ostream & operator<< (std::ostream & os, const ErrorCovariance3D & cov) {
    cov.print(os); return os;
  }

 private:
  void print(std::ostream &) const;
  F90bmat * ftnSelf_;
  boost::scoped_ptr<const GeometryIFS> geom_;
  const VariablesIFS ctrlvars_;
  util::DateTime time_;
  eckit::LocalConfiguration config_;
};

}  // namespace ifs
#endif  // IFS_IFS3DERRORCOVARIANCE_H_
