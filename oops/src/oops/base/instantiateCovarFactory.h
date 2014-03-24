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

#ifndef OOPS_BASE_INSTANTIATECOVARFACTORY_H_
#define OOPS_BASE_INSTANTIATECOVARFACTORY_H_

#include "oops/base/EnsembleCovariance.h"
#include "oops/base/HybridCovariance.h"
#include "oops/base/ModelSpaceCovarianceBase.h"

namespace oops {

template <typename MODEL> void instantiateCovarFactory() {
  static CovarMaker<MODEL, HybridCovariance<MODEL> >   makerHybrid_("hybrid");
  static CovarMaker<MODEL, EnsembleCovariance<MODEL> > makerEnsemble_("ensemble");
}

}  // namespace oops

#endif  // OOPS_BASE_INSTANTIATECOVARFACTORY_H_
