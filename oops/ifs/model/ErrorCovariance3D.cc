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

#include "model/ErrorCovariance3D.h"

#include "model/FieldsIFS.h"
#include "model/IfsFortran.h"
#include "model/GeometryIFS.h"
#include "model/IncrementIFS.h"
#include "model/ModelIFS.h"
#include "model/StateIFS.h"
#include "oops/base/Geometry.h"
#include "oops/base/Variables.h"
#include "util/Config.h"
#include "logger/Logger.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

ErrorCovariance3D::ErrorCovariance3D(const oops::Geometry & resol,
                                           const util::Config & bkgErrCovarConfig) {
  time_ = util::DateTime(bkgErrCovarConfig.getData("date"));
  const util::Config * configc = &bkgErrCovarConfig;
  GeometryIFS geom(resol);

  ifs_error_covariance_3d_setup_f90(&ftnSelf_, &configc, geom.toFortran());

  util::Config ctrlvars(bkgErrCovarConfig, util::ConfigEmpty());
  ctrlvars_.reset(new oops::Variables(ctrlvars));

  LOG(Trace) << "ErrorCovariance3D created";
}

// -----------------------------------------------------------------------------

ErrorCovariance3D::~ErrorCovariance3D() {
  ifs_error_covariance_3d_delete_f90(&ftnSelf_);
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::linearize(const StateIFS & xb, const oops::Geometry & resol) {
  geom_.reset(new oops::Geometry(resol));
  GeometryIFS geom(resol);
  ifs_error_covariance_3d_linearize_f90(&ftnSelf_, xb.getFields().toFortran(),
                                        geom.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::mult(const IncrementIFS & dxin,
                                IncrementIFS & dxout) const {
  dxout.zero();
  ifs_error_covariance_3d_mult_f90(&ftnSelf_,
      dxin.getFields().toFortran(), dxout.getFields().toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::inv_mult(const IncrementIFS & dxin,
                                    IncrementIFS & dxout) const {
  dxout.zero();
  ifs_error_covariance_3d_invmult_f90(&ftnSelf_,
      dxin.getFields().toFortran(), dxout.getFields().toFortran());
}

// -----------------------------------------------------------------------------
void ErrorCovariance3D::randomize(IncrementIFS & dx) const {
  ifs_error_covariance_3d_randomize_f90(&ftnSelf_, dx.getFields().toFortran());
}

// -----------------------------------------------------------------------------

}  // namespace ifs
