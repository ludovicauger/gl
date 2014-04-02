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

#include "model/GeometryIFS.h"

#include <string>

#include "model/IfsFortran.h"
#include "oops/base/Geometry.h"
#include "util/Config.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
GeometryIFS::GeometryIFS(const oops::Geometry & geom) {
  const util::Config * configc = &geom.config();
  ifs_geo_setup_f90(&f90geom_, &configc);
}
// -----------------------------------------------------------------------------
GeometryIFS::GeometryIFS(const GeometryIFS & other) {
  const F90geom * geo = other.f90geom_;
  ifs_geo_clone_f90(&geo, &f90geom_);
}
// -----------------------------------------------------------------------------
GeometryIFS::~GeometryIFS() {
  ifs_geo_delete_f90(&f90geom_);
}
// -----------------------------------------------------------------------------
}  // namespace ifs
