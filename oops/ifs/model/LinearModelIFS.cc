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

#include "model/LinearModelIFS.h"

#include <boost/shared_ptr.hpp>

#include "logger/Logger.h"
#include "model/GeometryIFS.h"
#include "model/ModelBias.h"
#include "model/ModelIFS.h"
#include "model/StateIFS.h"
#include "util/abor1_cpp.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
LinearModelIFS::LinearModelIFS(const GeometryIFS & resol, const util::Config & tlConf,
                               const ModelIFS & lrmodel)
  : ifsConfig_(0), tstep_(), resol_(resol), vars_(), traj_(), lrmodel_(lrmodel)
{
  tstep_ = util::Duration(tlConf.getData("tstep"));

  const util::Config * configc = &tlConf;
  ifs_setup_f90(&configc, resol.toFortran(), &ifsConfig_);

  util::Config tlvars(util::emptyConfig());
  vars_.reset(new oops::Variables(tlvars));

  LOG(Trace) << "LinearModelIFS created";
}
// -----------------------------------------------------------------------------
LinearModelIFS::~LinearModelIFS() {
  ifs_delete_f90(&ifsConfig_);
  for (trajIter jtra = traj_.begin(); jtra != traj_.end(); ++jtra) {
    ifs_wipe_traj_f90(&jtra->second);
  }
}
// -----------------------------------------------------------------------------
void LinearModelIFS::setTrajectory(const StateIFS & xx, const ModelBias &) {
  StateIFS xlr(xx, resol_);
  F90traj * ftraj = xlr.saveTrajectory(lrmodel_);
  traj_[xx.validTime()] = ftraj;
}
// -----------------------------------------------------------------------------
void LinearModelIFS::initTL(FieldsIFS & dx) const {
  trajICst itra = traj_.find(dx.time());
  if (itra == traj_.end()) {
    LOG(Error) << "IFS Model Trajectory not available at time " << dx.time();
    ABORT("IFS Model Trajectory not available");
  }
  ifs_prepare_integration_tl_f90(&ifsConfig_, dx.toFortran(), &itra->second);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::stepTL(FieldsIFS & dx, const ModelBiasIncrement &) const {
  trajICst itra = traj_.find(dx.time());
  if (itra == traj_.end()) {
    LOG(Error) << "IFS Model Trajectory not available at time " << dx.time();
    ABORT("IFS Model Trajectory not available");
  }
  ifs_propagate_tl_f90(&ifsConfig_, dx.toFortran(), &itra->second);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::initAD(FieldsIFS & dx) const {
  trajICst itra = traj_.find(dx.time());
  if (itra == traj_.end()) {
    LOG(Error) << "IFS Model Trajectory not available at time " << dx.time();
    ABORT("IFS Model Trajectory not available");
  }
  ifs_prepare_integration_ad_f90(&ifsConfig_, dx.toFortran(), &itra->second);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::stepAD(FieldsIFS & dx, ModelBiasIncrement &) const {
  trajICst itra = traj_.find(dx.time());
  if (itra == traj_.end()) {
    LOG(Error) << "IFS Model Trajectory not available at time " << dx.time();
    ABORT("IFS Model Trajectory not available");
  }
  ifs_propagate_ad_f90(&ifsConfig_, dx.toFortran(), &itra->second);
}
// -----------------------------------------------------------------------------
std::ostream & operator<<(std::ostream & outs, const LinearModelIFS & self) {
  typedef std::map< util::DateTime, F90traj * >::const_iterator trajICst;
  int size = self.traj_.size();
  outs << "IFS Model Trajectory, nstep=" << size << "\n";
  if (size>0) {
    outs << "IFS Model Trajectory: times are:";
    for (trajICst jtra = self.traj_.begin(); jtra != self.traj_.end(); ++jtra)
      outs << "  " << jtra->first;
  }
  return outs;
}
// -----------------------------------------------------------------------------

}  // namespace ifs
