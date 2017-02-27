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
#include "oops/runs/Run.h"
#include "test/interface/ObsErrorCovariance.h"

int main(int argc, char ** argv) {
  oops::Run run(argc, argv);
  test::ObsErrorCovariance<ifs::IfsTraits> tests;
  run.execute(tests);
  return 0;
};

