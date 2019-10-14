#ifndef IFS_IFSMODEL_H_
#define IFS_IFSMODEL_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "ifs/GeometryIFS.h"
#include "ifs/IfsFortran.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace ifs {
  class ModelBias;
  class StateIFS;

/*!
 *  IFS nonlinear model definition and configuration parameters.
 */


/// IFS model definition.

class ModelIFS: private boost::noncopyable, private util::ObjectCounter<ModelIFS> {
 public:
  static const std::string classname() {return "ifs::ModelIFS";}

  ModelIFS(const GeometryIFS &, const eckit::Configuration &);
  ModelIFS(const ModelIFS & );
  ~ModelIFS();

/// Model integration
  void initialize(StateIFS &) const;
  void step(StateIFS &, const ModelBias &) const;
  void finalize(StateIFS &) const;

  int getTrajectory(StateIFS & , const int) const;

/// Other utilities
  const util::Duration & timeResolution() const {return tstep_;}
  void check_contents(const std::string &) const ;

 const int & toFortran() const {return model_;}
 
  friend std::ostream & operator<< (std::ostream & os, const ModelIFS & mod) {
    mod.print(os); return os;
  }

 private:
  void print(std::ostream &) const;
  int model_;
  util::Duration tstep_;
  const GeometryIFS geom_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_IFSMODEL_H_
