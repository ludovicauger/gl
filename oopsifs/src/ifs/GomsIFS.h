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
  class ObsSpaceODB;
  class VariablesIFS;
  class ModelIFS;
  class LinearModelIFS;

/// GomsIFS class to handle local model values.

class GomsIFS : private boost::noncopyable, private util::ObjectCounter<GomsIFS> {
 public:
  static const std::string classname() {return "ifs::GomsIFS";}

  GomsIFS(const ObsSpaceODB & odb, const VariablesIFS & var,
          const util::DateTime &, const util::DateTime &,
          const GeometryIFS & geom, const ModelIFS & model)
    : gom_(new GomData(odb, var, geom, model))
  {}

  GomsIFS(const ObsSpaceODB & odb, const VariablesIFS & var,
          const util::DateTime &, const util::DateTime &,
          const GeometryIFS & geom, const LinearModelIFS & linmodel)
    : gom_(new GomData(odb, var, geom, linmodel))
  {}

  ~GomsIFS() {}

  void zero() {gom_->zero();}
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
