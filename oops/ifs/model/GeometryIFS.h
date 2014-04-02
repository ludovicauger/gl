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

#ifndef IFS_MODEL_IFSGEOMETRY_H_
#define IFS_MODEL_IFSGEOMETRY_H_

#include <string>

#include "model/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace oops {
  class Geometry;
}

namespace util {
  class Config;
}

namespace ifs {

/// GeometryIFS handles geometry for IFS model.

class GeometryIFS : private util::ObjectCounter<GeometryIFS> {
 public:
  static const std::string classname() {return "ifs::GeometryIFS";}

  explicit GeometryIFS(const oops::Geometry &);
  GeometryIFS(const GeometryIFS &);
  ~GeometryIFS();

  F90geom ** toFortran() {return &f90geom_;}
  const F90geom * const * toFortran() const {return &f90geom_;}
 private:
  F90geom * f90geom_;
};

}  // namespace ifs

#endif  // IFS_MODEL_IFSGEOMETRY_H_
