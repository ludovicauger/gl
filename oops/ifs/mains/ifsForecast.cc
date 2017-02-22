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
#include "oops/runs/Forecast.h"

int main(int argc, char ** argv) {
  ifs::RunIFS run(argc, argv);
  oops::Forecast<ifs::IfsTraits> fc;
  run.execute(fc);
  return 0;
};

