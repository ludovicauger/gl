
#include "ifs/RunIFS.h"

#include "ifs/IfsFortran.h"
#include "util/Logger.h"
#include "oops/runs/Run.h"
#include "eckit/config/Configuration.h"

extern "C" {
  void set_err_trap_();
}

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------

RunIFS::RunIFS(int argc, char ** argv) : oops::Run(argc, argv) {
  Log::trace() << "Creating RunIFS" << std::endl;
  set_err_trap_();
  const eckit::Configuration * confptr = &config();

//  *************************************
//  *** ifs_init_f90 should disappear ***
//  *************************************
  Log::trace() << "Calling IFS_INIT" << std::endl;
  mpi_init_f90();
  ifs_init_f90(&confptr);
  Log::trace() << "IFS_INIT done" << std::endl;
//  *************************************
//  *** ifs_init_f90 should disappear ***
//  *************************************

  Log::trace() << "RunIFS created" << std::endl;
}

// -----------------------------------------------------------------------------

RunIFS::~RunIFS() {
  Log::trace() << "Destructing RunIFS" << std::endl;
  mpi_finalize_f90();
  Log::trace() << "MPI finalized" << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace ifs
