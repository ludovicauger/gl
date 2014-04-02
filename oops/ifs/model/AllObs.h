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

#ifndef IFS_MODEL_ALLOBS_H_
#define IFS_MODEL_ALLOBS_H_

#include <string>
#include <vector>

#include <boost/noncopyable.hpp>

#include "model/IfsFortran.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace oops {
  class NullObsAux;
}

namespace util {
  class Config;
  class DateTime;
}

namespace ifs {
  class AllObsTraj;
  class GomsIFS;
  class LocationsIFS;
  class ObsVector;

/// All observations for IFS
/*!
 *  AllObs for IFS
 */

class AllObs : private boost::noncopyable, private util::ObjectCounter<AllObs> {
 public:
  static const std::string classname() {return "ifs::AllObs";}

  static AllObs * create(const util::Config &) {return new AllObs();}
  ~AllObs();

// Obs Operators
  void obsEquiv(const GomsIFS &, ObsVector &, const oops::NullObsAux &) const;
  void obsEquiv(const GomsIFS &, ObsVector &, const oops::NullObsAux &, AllObsTraj &) const;

  void obsEquivTL(const GomsIFS &, ObsVector &, const oops::NullObsAux &,
                  const AllObsTraj &) const;

  void obsEquivAD(GomsIFS &, const ObsVector &, oops::NullObsAux &,
                  const AllObsTraj &) const;

// Other
  LocationsIFS * locations(const util::DateTime &, const util::DateTime &) const;
  GomsIFS * newGOM(const util::DateTime &, const util::DateTime &) const;
  AllObsTraj * newObsTraj() const;
  ObsVector * distribute(const util::Config &,
                      const util::DateTime &, const util::DateTime &);
  ObsVector * read(const std::string &) const;
  void save(const std::string &, const ObsVector &) const;
  const std::string obsname() const {return name_;}

 private:
  AllObs();

  std::string name_;
  F90obop * f90obs_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_MODEL_ALLOBS_H_
