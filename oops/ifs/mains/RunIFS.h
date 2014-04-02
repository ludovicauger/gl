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

#ifndef IFS_MAINS_RUNIFS_H_
#define IFS_MAINS_RUNIFS_H_

#include "logger/Logger.h"
#include "model/IfsFortran.h"
#include "oops/runs/Run.h"
#include "util/Config.h"

extern "C" {
  void set_err_trap_();
}

namespace ifs {

/*!
 *  RunIFS encapsulates one IFS OOPS run.
 */

// -----------------------------------------------------------------------------

template<typename TASK> class RunIFS : public oops::Run<TASK> {
 public:
  RunIFS(int argc, char ** argv): oops::Run<TASK>(argc, argv) {}
  ~RunIFS();

 private:
  void setup(const util::Config &);
};

// =============================================================================

template<typename TASK>
RunIFS<TASK>::~RunIFS() {
  LOG(Trace) << "Destructing RunIFS";
  mpi_finalize_f90();
  LOG(Trace) << "MPI finalized";
}

// -----------------------------------------------------------------------------

template<typename TASK>
void RunIFS<TASK>::setup(const util::Config & config) {
  LOG(Trace) << "Setup MPI";
  mpi_setup_f90();
  set_err_trap_();
//  *************************************
//  *** ifs_init_f90 should disappear ***
//  *************************************
  LOG(Trace) << "Setup IFS";
  const util::Config * confptr = &config;
  ifs_init_f90(&confptr);
//  *************************************
//  *** ifs_init_f90 should disappear ***
//  *************************************
}

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_MAINS_RUNIFS_H_
