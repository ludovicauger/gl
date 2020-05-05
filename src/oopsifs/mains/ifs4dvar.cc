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

#include <omp.h>

#include "ifs/IfsFortran.h"
#include "ifs/IfsTraits.h"
#include "ifs/RunIFS.h"
#include "ifs/instantiateObsErrorFactory.h"
#include "ifs/instantiateTlmFactory.h"
#include "ifs/instantiateIFSMatricesFactory.h"
#include "util/Logger.h"
#include "oops/runs/Variational.h"

using oops::Log;

int main(int argc, char ** argv) {
  ifs::mpi_init_f90();
  
  ifs::RunIFS run(argc, argv);

  ifs::instantiateObsErrorFactory();
  ifs::instantiateTlmFactory();
  ifs::instantiateIFSMatricesFactory();

  oops::Variational<ifs::IfsTraits> var;

  int nt = omp_get_max_threads();
  Log::info() << "Maximum number of OpenMP threads: " << nt << std::endl;

  int test=0;
  while ((::getenv("OOPS_TEST_DEBUG")!=0) && (test==0)) {
    sleep(1);
  }
  run.execute(var);
  return 0;
};

