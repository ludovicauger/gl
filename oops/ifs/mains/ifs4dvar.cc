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

#include "logger/Logger.h"
#include "mains/RunIFS.h"
#include "model/IfsTraits.h"
#include "model/instantiateCovarFactory.h"
#include "model/instantiateObsErrorFactory.h"
#include "oops/runs/Variational.h"

int main(int argc, char ** argv) {
  ifs::instantiateCovarFactory();
  ifs::instantiateObsErrorFactory();
  ifs::RunIFS< oops::Variational<ifs::IfsTraits> > run(argc, argv);

  int nt = omp_get_max_threads();
  LOG(Info) << "Maximum number of OpenMP threads: " << nt;

  int info = run.execute();
  return info;
};

