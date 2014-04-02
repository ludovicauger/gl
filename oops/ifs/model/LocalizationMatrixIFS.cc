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

#include "model/LocalizationMatrixIFS.h"

#include "model/IfsFortran.h"
#include "model/GeometryIFS.h"
#include "model/IncrementIFS.h"
#include "oops/base/Geometry.h"
#include "util/Config.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

LocalizationMatrixIFS::LocalizationMatrixIFS(const oops::Geometry & resol,
                                             const util::Config & conf) {
  const util::Config * configc = &conf;
  GeometryIFS geom(resol);
  ifs_localization_setup_f90(&ftnSelf_, &configc, geom.toFortran());
}

// -----------------------------------------------------------------------------

LocalizationMatrixIFS::~LocalizationMatrixIFS() {
  ifs_localization_delete_f90(&ftnSelf_);
}

// -----------------------------------------------------------------------------

void LocalizationMatrixIFS::multiply(IncrementIFS & dx) const {
  dx.zero();
  ifs_localization_mult_f90(&ftnSelf_, dx.getFields().toFortran());
}

// -----------------------------------------------------------------------------

}  // namespace ifs
