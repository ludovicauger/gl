#ifndef IFS_OBSSPACEODB_H_
#define IFS_OBSSPACEODB_H_

#include <string>

#include <boost/noncopyable.hpp>

#include "ifs/IfsFortran.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "ifs/ObsVector.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace ifs {

static int nbodb_=0;
static F90ODB theodb_=0;

// -----------------------------------------------------------------------------
class ObsSpaceODB : private boost::noncopyable,
                    private util::ObjectCounter<ObsSpaceODB>  {
 public:
  static const std::string classname() {return "ifs::ObsSpaceODB";}

  explicit ObsSpaceODB(const eckit::Configuration &, const util::DateTime &, const util::DateTime &);
  ~ObsSpaceODB();

  void generateDistribution(const eckit::Configuration &);
  void printJo(const ObsVector &, const ObsVector &);

  const util::DateTime & windowStart() const {return winbgn_;}
  const util::DateTime & windowEnd() const {return winend_;}
  const util::Duration & windowLength() const {return winlen_;}

  friend std::ostream & operator<< (std::ostream & os, const ObsSpaceODB & odb) {
    odb.print(os); return os;
  }

  F90ODB toFortran() {return f90odb_;}
  const F90ODB toFortran() const {return f90odb_;}

 private:
  void print(std::ostream &) const;
  const util::DateTime winbgn_;
  const util::DateTime winend_;
  const util::Duration winlen_;
  F90ODB f90odb_;  // Should be scoped_ptr
};
// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_OBSSPACEODB_H_
