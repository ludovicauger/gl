#ifndef IFS_IFSTLM_H_
#define IFS_IFSTLM_H_

#include <map>
#include <string>

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "oops/interface/LinearModelBase.h"

#include "ifs/IfsTraits.h"

#include "util/Duration.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace ifs {

// -----------------------------------------------------------------------------
/// IFS linear model definition.

class LinearModelIFS : public oops::LinearModelBase<IfsTraits>,
                       private util::ObjectCounter<LinearModelIFS> {
 public:
  static const std::string classname() {return "ifs::LinearModelIFS";}

  LinearModelIFS(const GeometryIFS &, const eckit::Configuration &);
  ~LinearModelIFS();

/// Model trajectory computation
  void setTrajectory(const StateIFS &, StateIFS &, const ModelBias &);

/// Run the TLM and its adjoint
  void initializeTL(IncrementIFS &) const;
  void stepTL(IncrementIFS &, const ModelBiasIncrement &) const;
  void finalizeTL(IncrementIFS &) const;

  void initializeAD(IncrementIFS &) const;
  void stepAD(IncrementIFS &, ModelBiasIncrement &) const;
  void finalizeAD(IncrementIFS &) const;

/// Other utilities
  const util::Duration & timeResolution() const {return tstep_;}
  const GeometryIFS & resolution() const {return resol_;}
  const int & toFortran() const {return tlm_;}
  void check_contents(const std::string &) const ;
 
  friend std::ostream & operator<< (std::ostream & os, const LinearModelIFS & tlm) {
    tlm.print(os); return os;
  }

 private:
  void print(std::ostream &) const;

  typedef std::map< util::DateTime, int >::iterator trajIter;
  typedef std::map< util::DateTime, int >::const_iterator trajICst;

// Data
  int tlm_;
  util::Duration tstep_;
  const GeometryIFS & resol_;
  std::map< util::DateTime, int > traj_;
  const ModelIFS lrmodel_;
};
// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_IFSTLM_H_
