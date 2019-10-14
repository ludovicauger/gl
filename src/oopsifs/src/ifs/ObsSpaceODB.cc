#include "ifs/ObsSpaceODB.h"

#include "eckit/config/LocalConfiguration.h"
#include "ifs/GeometryIFS.h"
#include "ifs/ObsVector.h"
#include "ifs/IfsFortran.h"
#include "util/Logger.h"
#include "util/DateTime.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------

ObsSpaceODB::ObsSpaceODB(const eckit::Configuration & config,
                         const util::DateTime & bgn, const util::DateTime & end)
  : winbgn_(bgn), winend_(end), winlen_(end - bgn)
{
  const GeometryIFS geom(eckit::LocalConfiguration(config, "local_geom_obs_space"));
  if (nbodb_ == 0) {
    const eckit::Configuration * configc = &config;
    odb_setup_f90(theodb_, geom.toFortran(), winlen_.toSeconds(), &configc);
  }
  f90odb_ = theodb_;
  nbodb_ += 1;
  Log::trace() << "ObsSpaceODB constructed" << std::endl;
}

// -----------------------------------------------------------------------------

ObsSpaceODB::~ObsSpaceODB() {
  nbodb_ -= 1;
  if (nbodb_ == 0) {
    odb_delete_f90(theodb_);
  }
  Log::trace() << "ObsSpaceODB destructed" << std::endl;
}

// -----------------------------------------------------------------------------

void ObsSpaceODB::generateDistribution(const eckit::Configuration & config) {
  const eckit::Configuration * configc = &config;
  const util::DateTime * p1 = &winbgn_;
  const util::DateTime * p2 = &winend_;
  obs_generate_f90(f90odb_, &configc, &p1, &p2);
}

// -----------------------------------------------------------------------------

void ObsSpaceODB::printJo(const ObsVector & dy, const ObsVector & grad) { 
  obs_printjo_f90(f90odb_, dy.toFortran(), grad.toFortran());
}
 
// -----------------------------------------------------------------------------


void ObsSpaceODB::print(std::ostream & os) const {
  os << "ObsSpaceODB::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}// namespace ifs
