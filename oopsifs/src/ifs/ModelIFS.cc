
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
  Log::trace() << "ModelIFS::ModelIFS" << std::endl;
  tstep_ = util::Duration(config.getString("tstep"));
  Log::trace() << "ModelIFS: tstep is " << tstep_ << std::endl;

  const eckit::Configuration * configc = &config;
  ifs_setup_f90(model_, &configc, geom_.toFortran());

  Log::trace() << "ModelIFS created" << std::endl;
}
// -----------------------------------------------------------------------------
ModelIFS::~ModelIFS() {
  ifs_delete_f90(model_);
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
int ModelIFS::getTrajectory(StateIFS & xx) const {
  int ftraj = 0;
  util::Duration step(xx.validTime() - xx.refTime());
  int64_t secs = step.toSeconds();
  const util::DateTime * pt = &xx.refTime();
  ifs_prop_traj_f90(model_, xx.toFortran(), ftraj, &pt, secs);
  ASSERT(ftraj != 0);
  xx.validTime() = xx.refTime() + util::Duration(secs);
  return ftraj;
}
// -----------------------------------------------------------------------------
void ModelIFS::print(std::ostream & os) const {
  os << "ModelIFS::print not implemented yet.";
}
// -----------------------------------------------------------------------------

}  // namespace ifs
