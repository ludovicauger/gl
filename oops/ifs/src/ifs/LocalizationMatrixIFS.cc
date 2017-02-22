
#include "ifs/LocalizationMatrixIFS.h"

#include "eckit/config/Configuration.h"
#include "ifs/IfsFortran.h"
#include "ifs/GeometryIFS.h"
#include "ifs/IncrementIFS.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

LocalizationMatrixIFS::LocalizationMatrixIFS(const GeometryIFS & resol,
                                             const eckit::Configuration & conf) {
  const eckit::Configuration * configc = &conf;
  ifs_localization_setup_f90(&ftnSelf_, &configc, resol.toFortran());
}

// -----------------------------------------------------------------------------

LocalizationMatrixIFS::~LocalizationMatrixIFS() {
  ifs_localization_delete_f90(&ftnSelf_);
}

// -----------------------------------------------------------------------------

void LocalizationMatrixIFS::multiply(IncrementIFS & dx) const {
  dx.zero();
  ifs_localization_mult_f90(&ftnSelf_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void LocalizationMatrixIFS::print(std::ostream & os) const {
  os << "LocalizationMatrixIFS::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
