#ifndef IFS_ALLOBSTLAD_H_
#define IFS_ALLOBSTLAD_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "ifs/IfsFortran.h"
#include "ifs/ObsTraj.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace util {
  class DateTime;
}

namespace ifs {
  class AllObs;
  class GomsIFS;
  class ObsBias;
  class ObsBiasIncrement;
  class ObsVector;
  class ObsSpaceODB;
  class VariablesIFS;

// -----------------------------------------------------------------------------
/// TL and AD observation operators for IFS

class AllObsTLAD : private boost::noncopyable, private util::ObjectCounter<AllObsTLAD> {
 public:
  static const std::string classname() {return "ifs::AllObsTLAD";}

  static AllObsTLAD * create(const AllObs & obs) {return new AllObsTLAD(obs);}
  ~AllObsTLAD();

// Obs Operators
  void setTrajectory(const GomsIFS &, const ObsBias &);
  void obsEquivTL(const GomsIFS &, ObsVector &, const ObsBiasIncrement &) const;
  void obsEquivAD(GomsIFS &, const ObsVector &, ObsBiasIncrement &) const;

// Other
  boost::shared_ptr<const VariablesIFS> variables() const {return inputs_;}

  friend std::ostream & operator<< (std::ostream & os, const AllObsTLAD & obs) {
    obs.print(os); return os;
  }

  const ObsTraj & getGOM5() const {return *gom5_;}

 private:
  AllObsTLAD(const AllObs &);
  void print(std::ostream &) const;

  F90obop f90oper_;
  const ObsSpaceODB & odb_;
  boost::scoped_ptr<const ObsBias> obsbias5_;
  boost::shared_ptr<const VariablesIFS> inputs_;
  boost::scoped_ptr<const ObsTraj> gom5_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_ALLOBSTLAD_H_
