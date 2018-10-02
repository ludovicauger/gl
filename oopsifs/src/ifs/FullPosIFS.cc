
#include "ifs/FullPosIFS.h"

#include "ifs/IfsFortran.h"
#include "ifs/GeometryIFS.h"
#include "ifs/StateIFS.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

FullPosIFS::FullPosIFS(const eckit::Configuration & conf) {
  const eckit::Configuration * configc = &conf;
  ifs_fullpos_create_f90(ftnSelf_, &configc);
}

// -----------------------------------------------------------------------------

FullPosIFS::~FullPosIFS() {
  ifs_fullpos_delete_f90(ftnSelf_);
}

// -----------------------------------------------------------------------------

void FullPosIFS::initialize(const StateIFS & state) {
  ifs_fullpos_setup_f90(ftnSelf_, state.toFortran());
}

// -----------------------------------------------------------------------------

void FullPosIFS::process(const StateIFS & state , int istep) {
  ifs_fullpos_process_f90(ftnSelf_, state.toFortran(), istep);
}


}  // namespace ifs
