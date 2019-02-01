/* EA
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
#include "util/Logger.h"
#include "oops/runs/Variational.h"

using oops::Log;

int main(int argc, char ** argv) {
  ifs::mpi_init_f90();
  
  ifs::RunIFS run(argc, argv);

  ifs::instantiateObsErrorFactory();
  ifs::instantiateTlmFactory();

  oops::Variational<ifs::IfsTraits> var;

  int nt = omp_get_max_threads();
  Log::info() << "Maximum number of OpenMP threads: " << nt << std::endl;

  run.execute(var);
  return 0;
};

