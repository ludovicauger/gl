#include "ifs/LocationsIFS.h"

#include "ifs/IfsFortran.h"
#include "ifs/ObsSpaceODB.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/Logger.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

LocationsIFS::LocationsIFS(const ObsSpaceODB & odb,
                           const util::DateTime & t1, const util::DateTime & t2) {
  const util::Duration d1(t1 - odb.windowStart());
  const util::Duration d2(t2 - odb.windowStart());
  Log::info() << " t1 " << t1 << " t2 " << t2 << std::endl;
  ifs_obs_locations_f90(locs_, odb.toFortran(), d1.toSeconds(), d2.toSeconds());
}

// -----------------------------------------------------------------------------

LocationsIFS::~LocationsIFS() {
  ifs_locations_delete_f90(locs_);
}

// -----------------------------------------------------------------------------

}  // namespace ifs
