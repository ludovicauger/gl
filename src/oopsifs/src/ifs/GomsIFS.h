#ifndef IFS_GOMSIFS_H_
#define IFS_GOMSIFS_H_

#include <iostream>
#include <string>

#include <boost/noncopyable.hpp>
#include <boost/shared_ptr.hpp>

#include "ifs/GomData.h"
#include "util/ObjectCounter.h"

namespace oops {
  class DateTime;
}

namespace ifs {
  class GeometryIFS;
  class IncrementIFS;
  class ModelIFS;
  class ObsSpaceODB;
  class StateIFS;
  class VariablesIFS;

/// GomsIFS class to handle local model values.

class GomsIFS : private boost::noncopyable, private util::ObjectCounter<GomsIFS> {
 public:
  static const std::string classname() {return "ifs::GomsIFS";}

  GomsIFS(const ObsSpaceODB & odb, const VariablesIFS & var, const IncrementIFS & dx,
          const util::DateTime &, const util::DateTime &)
    : gom_(new GomData(odb, var, dx))
  {}
  GomsIFS(const ObsSpaceODB & odb, const VariablesIFS & var, const StateIFS & xx,
          const util::DateTime &, const util::DateTime &)
    : gom_(new GomData(odb, var, xx))
  {}

  ~GomsIFS() {}

  void zero() {gom_->zero();}
  void randomize() {gom_->randomize();}
  double dot_product_with(const GomsIFS & other) const {
    return gom_->dot_product_with(*other.gom_);
  }

  friend std::ostream & operator<< (std::ostream & os, const GomsIFS & gom) {
    os << *gom.gom_; return os;
  }

  const int & toFortran() const {return gom_->toFortran();}

// For obstraj constructor, not used by OOPS
  boost::shared_ptr<GomData> getData() const {return gom_;}

 private:
  boost::shared_ptr<GomData> gom_;
};

}   // namespace ifs
#endif  // IFS_GOMSIFS_H_
