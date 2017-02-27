#ifndef IFS_IFSLOCATIONS_H_
#define IFS_IFSLOCATIONS_H_

#include "util/ObjectCounter.h"

// Forward declarations
namespace util {
  class DateTime;
}

namespace ifs {
  class ObsSpaceODB;

/// LocationsIFS class to handle locations for IFS model.

class LocationsIFS : private util::ObjectCounter<LocationsIFS> {
 public:
  static const std::string classname() {return "ifs::LocationsIFS";}

  LocationsIFS(const ObsSpaceODB &,
               const util::DateTime &, const util::DateTime &);

  ~LocationsIFS();

  friend std::ostream & operator<< (std::ostream & os, const LocationsIFS & loc) {
    loc.print(os); return os;
  }

  const int & toFortran() const {return locs_;}

 private:
  void print(std::ostream &) const;
  int locs_;
};

}  // namespace ifs
#endif  // IFS_IFSLOCATIONS_H_
