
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
#include "util/Logger.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------

  AllObsTLAD::AllObsTLAD(const AllObs & obs) : f90oper_(obs.hop()), odb_(obs.odb()), inputs_() {
  inputs_.reset(new VariablesIFS(0, 1));
  // Temporary hack for defining variables. YT
  Log::trace() << "AllObsTLAD constructed" << std::endl;
}

// -----------------------------------------------------------------------------

AllObsTLAD::~AllObsTLAD() {
  Log::trace() << "AllObsTLAD destructed" << std::endl;
  f90oper_=0;
}

// -----------------------------------------------------------------------------

  void AllObsTLAD::setTrajectory(const GomsIFS & gom, const ObsBias & obias)  {
  Log::trace() << "AllObsTLAD setTrajectory" << std::endl;
  gom5_.reset(new ObsTraj(gom));
  obsbias5_.reset(new ObsBias (obias,(bool)1));
}

// -----------------------------------------------------------------------------

void AllObsTLAD::obsEquivTL(const GomsIFS & gom, ObsVector & ovec,
                            const ObsBiasIncrement & obc) const {
  ASSERT(f90oper_ != 0);
  allobs_equiv_tl_f90(f90oper_, odb_.toFortran(), gom.toFortran(), ovec.toFortran(),
                      obc.toFortran(), gom5_->toFortran(),obc.toFortran2(),obsbias5_->toFortran2());
}

// -----------------------------------------------------------------------------

void AllObsTLAD::obsEquivAD(GomsIFS & gom, const ObsVector & ovec, ObsBiasIncrement & obc) const {
  ASSERT(f90oper_ != 0);
  allobs_equiv_ad_f90(f90oper_, odb_.toFortran(), gom.toFortran(), ovec.toFortran(),
                      obc.toFortran(), gom5_->toFortran(),obc.toFortran2(),obsbias5_->toFortran2());
}

// -----------------------------------------------------------------------------

void AllObsTLAD::print(std::ostream & os) const {
  os << "AllObsTLAD::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
