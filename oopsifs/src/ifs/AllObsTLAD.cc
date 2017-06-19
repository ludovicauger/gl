
#include "ifs/AllObsTLAD.h"

#include "eckit/config/LocalConfiguration.h"
#include "ifs/AllObs.h"
#include "ifs/GomsIFS.h"
#include "ifs/ObsVector.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsBiasIncrement.h"
#include "ifs/ObsSpaceODB.h"
#include "ifs/IfsFortran.h"
#include "ifs/VariablesIFS.h"
#include "ifs/LinearModelIFS.h"
#include "util/Logger.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------

AllObsTLAD::AllObsTLAD(const AllObs & obs) : f90oper_(obs.hop()), odb_(obs.odb()), inputs_() {
  // Temporary hack for defining variables. YT
//  const long ilin = 1;  // 1 is for linear
//  const long ictl = 0;  // 1 is for control variable only
//  eckit::LocalConfiguration vars;
//  vars.set("linear", ilin);
//  vars.set("control", ictl);
//  inputs_.reset(new VariablesIFS(vars));
  inputs_.reset(new VariablesIFS(0, 1));
  // Temporary hack for defining variables. YT
  Log::trace() << "AllObsTLAD constructed" << std::endl;
}

// -----------------------------------------------------------------------------

AllObsTLAD::~AllObsTLAD() {
  Log::trace() << "AllObsTLAD destructed" << std::endl;
}

// -----------------------------------------------------------------------------

void AllObsTLAD::setTrajectory(const GomsIFS & gom, const ObsBias &) {
  Log::trace() << "AllObsTLAD setTrajectory" << std::endl;
  gom5_.reset(new ObsTraj(gom));
}

// -----------------------------------------------------------------------------

void AllObsTLAD::obsEquivTL(const GomsIFS & gom, ObsVector & ovec,
                            const ObsBiasIncrement & obc, const LinearModelIFS & model) const {
  ASSERT(f90oper_ != 0);
  allobs_equiv_tl_f90(&f90oper_, odb_.toFortran(), gom.toFortran(), ovec.toFortran(),
                      obc.toFortran(), gom5_->toFortran(), model.toFortran());
}

// -----------------------------------------------------------------------------

void AllObsTLAD::obsEquivAD(GomsIFS & gom, const ObsVector & ovec, ObsBiasIncrement & obc, const LinearModelIFS & model) const {
  ASSERT(f90oper_ != 0);
  allobs_equiv_ad_f90(&f90oper_, odb_.toFortran(), gom.toFortran(), ovec.toFortran(),
                      obc.toFortran(), gom5_->toFortran(), model.toFortran());
}

// -----------------------------------------------------------------------------

void AllObsTLAD::print(std::ostream & os) const {
  os << "AllObsTLAD::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
