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
//#include "oops/runs/Run.h"
//#include "ifs/RunIFS.h"
#include "ifs/RunTestIFS.h"
#include "test/interface/Increment.h"

int main(int argc, char ** argv) {
//  oops::Run run(argc, argv);
//  ifs::RunIFS run(argc, argv);
  ifs::RunTestIFS run(argc, argv);
  test::Increment<ifs::IfsTraits> tests;
  run.execute(tests);
  return 0;
};

