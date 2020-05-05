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

#include "ifs/IfsTraits.h"
#include "ifs/RunIFS.h"
#include "ifs/instantiateIFSMatricesFactory.h"
#include "oops/runs/Forecast.h"

int main(int argc, char ** argv) {
  ifs::RunIFS run(argc, argv);
  ifs::instantiateIFSMatricesFactory();
  oops::Forecast<ifs::IfsTraits> fc;
  int test=0;
  while ((::getenv("OOPS_TEST_DEBUG")!=0) && (test==0)) {
    sleep(1);
  }
  run.execute(fc);
  return 0;
};

