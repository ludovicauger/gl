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

#include "mains/RunIFS.h"
#include "model/IfsTraits.h"
#include "model/instantiateCovarFactory.h"
#include "oops/runs/Test.h"

int main(int argc, char ** argv) {
  ifs::instantiateCovarFactory();
  ifs::RunIFS< oops::Test<ifs::IfsTraits> > run(argc, argv);
  int info = run.execute();
  return info;
};

