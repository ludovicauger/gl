
#include "ifs/ModelIFS.h"

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/GeometryIFS.h"
#include "ifs/IfsFortran.h"
#include "ifs/ModelBias.h"
#include "ifs/StateIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/abor1_cpp.h"

using oops::Log;

namespace ifs {
// -----------------------------------------------------------------------------
ModelIFS::ModelIFS(const GeometryIFS & resol, const eckit::Configuration & config)
  : geom_(resol)
{
  Log::info() << "ModelIFS::ModelIFS" << std::endl;
  tstep_ = util::Duration(config.getString("tstep"));
  Log::info() << "ModelIFS: tstep is " << tstep_ << std::endl;

  const eckit::Configuration * configc = &config;
  bool linear(0);
  ifs_setup_f90(model_, &configc, geom_.toFortran(),linear);

  Log::info() << "ModelIFS created from config, model no " << model_ << std::endl;
}
// -----------------------------------------------------------------------------
ModelIFS::ModelIFS(const ModelIFS & model)
  : geom_(model.geom_)
{
  Log::info() << "ModelIFS::ModelIFS copy-constructor" << std::endl;
  tstep_ = model.tstep_;
  //Log::info() << "ModelIFS: tstep is " << tstep_ << std::endl;

  model.check_contents("ModelIFS contents of model before copying in copy-constructor : ");
  model_ = model.model_;
  model.check_contents("ModelIFS contents of model after copying in copy-constructor : ");
 
  Log::info() << "ModelIFS copy-created, copied (pointing to) model no "<< model_ << std::endl;
}
// -----------------------------------------------------------------------------

ModelIFS::~ModelIFS() {
  ifs_delete_f90(model_);
}
// -----------------------------------------------------------------------------
void ModelIFS::check_contents(const std::string & input) const {
  if (model_ != -999 ) {
    ifs_check_model_f90(model_, input.c_str(), input.size()+1);
  }
  else {
    Log::info() << " ModelIFS::check_contents called on a non-setup model, not executing" << std::endl;
  }
}
// -----------------------------------------------------------------------------
void ModelIFS::initialize(StateIFS & xx) const {
  const util::DateTime * pt = &xx.refTime();
  ifs_prepare_integration_f90(model_, xx.toFortran(), &pt);
}
// -----------------------------------------------------------------------------
void ModelIFS::step(StateIFS & xx, const ModelBias &) const {
  util::Duration step(xx.validTime() - xx.refTime());
  int64_t secs = step.toSeconds();
  const util::DateTime * pt = &xx.refTime();
  ifs_propagate_f90(model_, xx.toFortran(), &pt, secs);
  xx.validTime() = xx.refTime() + util::Duration(secs);
}
// -----------------------------------------------------------------------------
void ModelIFS::finalize(StateIFS & xx) const {}
// -----------------------------------------------------------------------------
int ModelIFS::getTrajectory(StateIFS & xx, const int ilinmodel) const {
  int ftraj = 0;
  util::Duration step(xx.validTime() - xx.refTime());
  int64_t secs = step.toSeconds();
  const util::DateTime * pt = &xx.refTime();

  // xx state was created by change of resolution so likely is not pointing to appropriate model
  xx.getFields_nonconst().setModel(*this); // model_ is an int; we want to pass the modelIfs reference itself
  ifs_prop_traj_f90(model_, ilinmodel, xx.toFortran(), ftraj, &pt, secs);
  ASSERT(ftraj != 0);
  xx.validTime() = xx.refTime() + util::Duration(secs);
  return ftraj;
}
// -----------------------------------------------------------------------------
void ModelIFS::print(std::ostream & os) const {
  os << "ModelIFS::print not implemented yet." << tstep_;
}
// -----------------------------------------------------------------------------

}  // namespace ifs
