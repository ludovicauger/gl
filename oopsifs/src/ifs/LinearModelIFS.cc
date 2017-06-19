
#include "ifs/LinearModelIFS.h"

#include <boost/shared_ptr.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"
#include "ifs/GeometryIFS.h"
#include "ifs/IncrementIFS.h"
#include "ifs/ModelBias.h"
#include "ifs/ModelIFS.h"
#include "ifs/StateIFS.h"
#include "util/abor1_cpp.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
LinearModelIFS::LinearModelIFS(const GeometryIFS & resol, const eckit::Configuration & tlConf)
  : tlm_(0), tstep_(tlConf.getString("tstep")), resol_(resol), traj_(),
    lrmodel_(resol_, eckit::LocalConfiguration(tlConf, "trajectory"))
{
  const eckit::Configuration * configc = &tlConf;
  ifs_setup_f90(tlm_, &configc, resol.toFortran());  // Same as NL model?
  Log::info() << "LinearModelIFS created" << std::endl;
}
// -----------------------------------------------------------------------------
LinearModelIFS::LinearModelIFS(const LinearModelIFS & other)
  : lrmodel_( other.lrmodel_ ), resol_(other.resol_) //geom_(other.geom_)
{
  Log::info() << "LinearModelIFS::LinearModelIFS copy-constructor" << std::endl;
  tstep_ = other.tstep_;
  //Log::info() << "LinearModelIFS: tstep is " << tstep_ << std::endl;

  other.check_contents("LinearModelIFS contents of model before copying in copy-constructor : ");
  tlm_ = other.tlm_;
  other.check_contents("LinearModelIFS contents of model after copying in copy-constructor : ");
 
  Log::info() << "LinearModelIFS copy-created, copied (pointing to) model no "<< tlm_ << std::endl;
}
// -----------------------------------------------------------------------------
LinearModelIFS::~LinearModelIFS() {
  ifs_delete_f90(tlm_);
  for (trajIter jtra = traj_.begin(); jtra != traj_.end(); ++jtra) {
    ifs_wipe_traj_f90(jtra->second);
  }
  Log::info() << "LinearModelIFS destructed" << std::endl;
}
// -----------------------------------------------------------------------------
 void LinearModelIFS::setTrajectory(const StateIFS & xx, StateIFS & xlr, const ModelBias &) {
   //StateIFS xlr(resol_, xx);
   xlr.changeResolution(xx);
   traj_[xx.validTime()] = lrmodel_.getTrajectory(xlr);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::initializeTL(IncrementIFS & dx) const {
  // dx increment is likely is not pointing to appropriate model
  dx.getFields_nonconst().setModel(*this); // model_ is an int; we want to pass the modelIfs reference itself

  trajICst itra = traj_.find(dx.validTime());
  if (itra == traj_.end()) {
    Log::error() << "IFS Model Trajectory not available at time " << dx.validTime() << std::endl;
    ABORT("IFS Model Trajectory not available");
  }
  const util::DateTime * pt = &dx.refTime();
  ifs_prepare_integration_tl_f90(tlm_, dx.toFortran(), itra->second, &pt);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::stepTL(IncrementIFS & dx, const ModelBiasIncrement &) const {
  trajICst itra = traj_.find(dx.validTime());
  if (itra == traj_.end()) {
    Log::error() << "IFS Model Trajectory not available at time " << dx.validTime() << std::endl;
    ABORT("IFS Model Trajectory not available");
  }
  util::Duration step(dx.validTime() - dx.refTime());
  int64_t secs = step.toSeconds();
  const util::DateTime * pt = &dx.refTime();
  ifs_propagate_tl_f90(tlm_, dx.toFortran(), itra->second, &pt, secs);
  dx.validTime() = dx.refTime() + util::Duration(secs);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::finalizeTL(IncrementIFS & dx) const {
  ifs_finalize_integration_tlm_f90(dx.toFortran());
}
// -----------------------------------------------------------------------------
void LinearModelIFS::initializeAD(IncrementIFS & dx) const {
  // dx increment is likely is not pointing to appropriate model
  dx.getFields_nonconst().setModel(*this); // model_ is an int; we want to pass the modelIfs reference itself

  trajICst itra = traj_.find(dx.validTime());
  if (itra == traj_.end()) {
    Log::error() << "IFS Model Trajectory not available at time " << dx.validTime() << std::endl;
    ABORT("IFS Model Trajectory not available");
  } else {
    Log::debug() << "initializeAD: IFS Model Trajectory at time " << dx.validTime() << std::endl;
  }
  int64_t secs;
  const util::DateTime * pt = &dx.refTime();
  ifs_prepare_integration_ad_f90(tlm_, dx.toFortran(), itra->second, &pt, secs);
  dx.validTime() = dx.refTime() + util::Duration(secs);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::stepAD(IncrementIFS & dx, ModelBiasIncrement &) const {
  dx.validTime() = dx.validTime() - tstep_;
  trajICst itra = traj_.find(dx.validTime());
  if (itra == traj_.end()) {
    Log::error() << "IFS Model Trajectory not available at time " << dx.validTime() << std::endl;
    ABORT("IFS Model Trajectory not available");
  } else {
    Log::debug() << "stepAD: IFS Model Trajectory at time " << dx.validTime() << std::endl;
  }
  util::Duration step(dx.validTime() - dx.refTime());
  int64_t secs = step.toSeconds();
  const util::DateTime * pt = &dx.refTime();
  ifs_propagate_ad_f90(tlm_, dx.toFortran(), itra->second, &pt, secs);
}
// -----------------------------------------------------------------------------
void LinearModelIFS::finalizeAD(IncrementIFS & dx) const {
  Log::debug() << "finalizeAD: IFS time " << dx.validTime() << std::endl;
  ifs_finalize_integration_tlm_f90(dx.toFortran());
}
// -----------------------------------------------------------------------------
void LinearModelIFS::check_contents(const std::string & input) const {
  if (tlm_ != -999 ) {
    ifs_check_model_f90(tlm_, input.c_str(), input.size()+1);
  }
  else {
    Log::info() << " LinearModelIFS::check_contents called on a non-setup model, not executing" << std::endl;
  }
}
// -----------------------------------------------------------------------------
void LinearModelIFS::print(std::ostream & os) const {
  int size = traj_.size();
  os << "IFS Model Trajectory, nstep=" << size << std::endl;
  if (size>0) {
    os << "IFS Model Trajectory: times are:";
    for (trajICst jtra = traj_.begin(); jtra != traj_.end(); ++jtra)
      os << "  " << jtra->first;
  }
}
// -----------------------------------------------------------------------------

}  // namespace ifs
