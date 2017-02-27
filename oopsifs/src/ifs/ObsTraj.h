#ifndef IFS_OBSTRAJ_H_
#define IFS_OBSTRAJ_H_

#include <iostream>
#include <string>

#include <boost/noncopyable.hpp>
#include <boost/shared_ptr.hpp>

#include "ifs/GomData.h"
#include "ifs/GomsIFS.h"
#include "util/ObjectCounter.h"

namespace oops {
  class DateTime;
}

namespace ifs {
  class GeometryIFS;
  class ObsSpaceODB;
  class VariablesIFS;

/// ObsTraj class to handle local model values.

class ObsTraj : private boost::noncopyable, private util::ObjectCounter<ObsTraj> {
 public:
  static const std::string classname() {return "ifs::ObsTraj";}

  explicit ObsTraj(const GomsIFS & gom) : gom_(gom.getData()) {}

  ~ObsTraj() {}

  friend std::ostream & operator<< (std::ostream & os, const ObsTraj & gom) {
    os << *gom.gom_; return os;
  }

  const int & toFortran() const {return gom_->toFortran();}

 private:
  boost::shared_ptr<GomData> gom_;
};

}   // namespace ifs
#endif  // IFS_OBSTRAJ_H_
