#ifndef IFS_GOMDATA_H_
#define IFS_GOMDATA_H_

#include <iostream>
#include <string>

#include <boost/noncopyable.hpp>

#include "ifs/ObsSpaceODB.h"
#include "ifs/VariablesIFS.h"
#include "util/ObjectCounter.h"

namespace ifs {
  class FieldsIFS;
  class GeometryIFS;
  class ModelIFS;
  class LinearModelIFS;

/// GomData class to handle local model values.

class GomData : private boost::noncopyable, private util::ObjectCounter<GomData> {
 public:
  static const std::string classname() {return "ifs::GomData";}

  GomData(const ObsSpaceODB &, const VariablesIFS &,
          const GeometryIFS &, const ModelIFS &);

  GomData(const ObsSpaceODB &, const VariablesIFS &,
          const GeometryIFS &, const LinearModelIFS &);

  ~GomData();

  void zero();
  double dot_product_with(const GomData &) const;

  friend std::ostream & operator<< (std::ostream & os, const GomData & gom) {
    gom.print(os); return os;
  }

  const int & toFortran() const {return goms_;}

 private:
  void print(std::ostream &) const;

  int goms_;
  const ObsSpaceODB & odb_;
  const VariablesIFS & var_;
};

}   // namespace ifs
#endif  // IFS_GOMDATA
