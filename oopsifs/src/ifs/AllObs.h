#ifndef IFS_ALLOBS_H_
#define IFS_ALLOBS_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/shared_ptr.hpp>

#include "ifs/IfsFortran.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace util {
  class DateTime;
}

namespace ifs {
  class GomsIFS;
  class ObsVector;
  class ObsBias;
  class ObsSpaceODB;
  class VariablesIFS;
  class ModelIFS;

/// All observations for IFS

class AllObs : private boost::noncopyable, private util::ObjectCounter<AllObs> {
 public:
  static const std::string classname() {return "ifs::AllObs";}

  static AllObs * create(ObsSpaceODB & odb, const eckit::Configuration &) {return new AllObs(odb);}
  ~AllObs();

// Obs Operators
  void obsEquiv(const GomsIFS &, ObsVector &, const ObsBias &, const ModelIFS &) const;

// Other
  void generateObsError(const eckit::Configuration &);
  boost::shared_ptr<const VariablesIFS> variables() const {return inputs_;}

  const ObsSpaceODB & odb() const {return odb_;}
  const F90obop * hop() const {return f90oper_;}

  friend std::ostream & operator<< (std::ostream & os, const AllObs & obs) {
    obs.print(os); return os;
  }

 private:
  AllObs(ObsSpaceODB &);
  void print(std::ostream &) const;

  F90obop * f90oper_;
  ObsSpaceODB & odb_;
  boost::shared_ptr<const VariablesIFS> inputs_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_ALLOBS_H_
