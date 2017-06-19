
#include "ifs/AllObs.h"

#include "eckit/config/LocalConfiguration.h"
#include "ifs/GomsIFS.h"
#include "ifs/ObsVector.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsSpaceODB.h"
#include "ifs/IfsFortran.h"
#include "ifs/VariablesIFS.h"
#include "ifs/ModelIFS.h"
#include "util/Logger.h"
#include "util/DateTime.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------

AllObs::AllObs(ObsSpaceODB & odb) : f90oper_(0), odb_(odb), inputs_() {
  obs_oper_setup_f90(odb_.toFortran(), &f90oper_);
  // Temporary hack for defining variables. YT
//  const long ilin = 0;  // 1 is for linear
//  const long ictl = 0;  // 1 is for control variable only
//  eckit::LocalConfiguration vars;
//  vars.set("linear", ilin);
//  vars.set("control", ictl);
  inputs_.reset(new VariablesIFS(0, 0));
  // Temporary hack for defining variables. YT
  Log::trace() << "AllObs constructed" << std::endl;
}

// -----------------------------------------------------------------------------

AllObs::~AllObs() {
  obs_oper_delete_f90(&f90oper_);
  Log::trace() << "AllObs destructed" << std::endl;
}

// -----------------------------------------------------------------------------

void AllObs::obsEquiv(const GomsIFS & gom, ObsVector & ovec,
                      const ObsBias & obc, const ModelIFS & model) const {
  ASSERT(f90oper_ != 0);
  allobs_equiv_f90(&f90oper_, odb_.toFortran(), gom.toFortran(), ovec.toFortran(),
                   obc.toFortran(), model.toFortran());
}

// -----------------------------------------------------------------------------

void AllObs::generateObsError(const eckit::Configuration & conf) {
  const eckit::Configuration * config = &conf;
  allobs_seterror_f90(odb_.toFortran(), &f90oper_, &config);
}

// -----------------------------------------------------------------------------

void AllObs::print(std::ostream & os) const {
  os << "AllObs::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
