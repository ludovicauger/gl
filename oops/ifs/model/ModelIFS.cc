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

#include "model/ModelIFS.h"

#include "logger/Logger.h"
#include "model/FieldsIFS.h"
#include "model/GeometryIFS.h"
#include "model/IfsFortran.h"
#include "model/ModelBias.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/asser1.h"

namespace ifs {
// -----------------------------------------------------------------------------
ModelIFS::ModelIFS(const GeometryIFS & resol, const util::Config & config)
  : geom_(resol)
{
  LOG(Trace) << "ModelIFS::ModelIFS";
  tstep_ = util::Duration(config.getData("tstep"));
  LOG(Trace) << "ModelIFS: tstep is " << tstep_;

  const util::Config * configc = &config;
  ifs_setup_f90(&configc, geom_.toFortran(), &ifsConfig_);

  util::Config modelvars(util::emptyConfig());
  vars_.reset(new oops::Variables(modelvars));

  LOG(Trace) << "ModelIFS created";
}
// -----------------------------------------------------------------------------
ModelIFS::~ModelIFS() {
  ifs_delete_f90(&ifsConfig_);
}
// -----------------------------------------------------------------------------
void ModelIFS::init(FieldsIFS & xx) const {
  ifs_prepare_integration_f90(&ifsConfig_, xx.toFortran());
}
// -----------------------------------------------------------------------------
void ModelIFS::step(FieldsIFS & xx, const ModelBias & mctl) const {
  ifs_propagate_f90(&ifsConfig_, xx.toFortran());
}
// -----------------------------------------------------------------------------
F90traj * ModelIFS::stepTraj(FieldsIFS & xx) const {
  F90traj * ftraj = 0;
  ifs_prop_traj_f90(&ifsConfig_, xx.toFortran(), &ftraj);
  ASSERT(ftraj != 0);
  return ftraj;
}
// -----------------------------------------------------------------------------
}  // namespace ifs
