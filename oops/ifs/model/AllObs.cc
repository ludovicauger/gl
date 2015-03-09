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

#include "model/AllObs.h"

#include <cmath>

#include "model/AllObsTraj.h"
#include "model/GomsIFS.h"
#include "model/LocationsIFS.h"
#include "model/ObsVector.h"
#include "model/ObsBias.h"
#include "model/ObsBiasIncrement.h"
#include "model/IfsFortran.h"
#include "logger/Logger.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/asser1.h"

namespace ifs {

// -----------------------------------------------------------------------------

AllObs::AllObs(): name_("AllObs") {
  allobs_setup_f90(&f90obs_);
  LOG(Trace) << "AllObs constructed";
}

// -----------------------------------------------------------------------------

AllObs::~AllObs() {
  allobs_delete_f90(&f90obs_);
  LOG(Trace) << "AllObs destructed";
}

// -----------------------------------------------------------------------------

void AllObs::obsEquiv(const GomsIFS & gom, ObsVector & ovec,
                      const ObsBias & octl) const {
  ASSERT(f90obs_ != 0);
  allobs_equiv_f90(&f90obs_, gom.toFortran(), ovec.toFortran());
}

// -----------------------------------------------------------------------------

void AllObs::obsEquiv(const GomsIFS & gom, ObsVector & ovec,
                      const ObsBias & octl, AllObsTraj & traj) const {
  ASSERT(f90obs_ != 0);
  allobs_equivtra_f90(&f90obs_, gom.toFortran(), ovec.toFortran(), traj.toFortran());
}

// -----------------------------------------------------------------------------

void AllObs::obsEquivTL(const GomsIFS & gom, ObsVector & ovec,
                        const ObsBiasIncrement & octl, const AllObsTraj & traj) const {
  ASSERT(f90obs_ != 0);
  allobs_equiv_tl_f90(&f90obs_, gom.toFortran(), ovec.toFortran(), traj.toFortran());
}

// -----------------------------------------------------------------------------

void AllObs::obsEquivAD(GomsIFS & gom, const ObsVector & ovec,
                        ObsBiasIncrement & octl, const AllObsTraj & traj) const {
  ASSERT(f90obs_ != 0);
  allobs_equiv_ad_f90(&f90obs_, gom.toFortran(), ovec.toFortran(), traj.toFortran());
}

// -----------------------------------------------------------------------------

LocationsIFS * AllObs::locations(const util::DateTime & t1,
                                 const util::DateTime & t2) const {
  const util::DateTime * p1 = &t1;
  const util::DateTime * p2 = &t2;
  F90locs * floc;
  allobs_locations_f90(&f90obs_, &p1, &p2, &floc);
  LocationsIFS * ploc = new LocationsIFS(floc);
  return ploc;
}

// -----------------------------------------------------------------------------

GomsIFS * AllObs::newGOM(const util::DateTime & t1,
                         const util::DateTime & t2,
                         const bool linear) const {
  GomsIFS * pgom = new GomsIFS(linear);
  return pgom;
}

// -----------------------------------------------------------------------------

AllObsTraj * AllObs::newObsTraj() const {
  AllObsTraj * pgom5 = new AllObsTraj();
  LOG(Trace) << "AllObsTraj created from AllObs:getTraj";
  return pgom5;
}

// -----------------------------------------------------------------------------

ObsVector * AllObs::distribute(const util::Config & config,
                            const util::DateTime & t1,
                            const util::DateTime & t2) {
  const util::Config * configc = &config;
  const util::DateTime * p1 = &t1;
  const util::DateTime * p2 = &t2;
  ObsVector * pvec = new ObsVector();
  allobs_generate_f90(&f90obs_, &configc, &p1, &p2, pvec->toFortran());
  return pvec;
}

// -----------------------------------------------------------------------------

ObsVector * AllObs::read(const std::string & name) const {
  ObsVector * pvec = new ObsVector();
  ifs_obsvec_read_f90(pvec->toFortran(), name.c_str(), name.size());
  return pvec;
}

// -----------------------------------------------------------------------------

void AllObs::save(const std::string & name, const ObsVector & ov) const {
  ifs_obsvec_write_f90(ov.toFortran(), name.c_str(), name.size());
}

// -----------------------------------------------------------------------------

}  // namespace ifs
