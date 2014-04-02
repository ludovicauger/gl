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

#ifndef IFS_MODEL_IFSTRAITS_H_
#define IFS_MODEL_IFSTRAITS_H_

#include "model/AllObs.h"
#include "model/AllObsTraj.h"
#include "model/GomsIFS.h"
#include "model/IncrementIFS.h"
#include "model/LocationsIFS.h"
#include "model/ModelIFS.h"
#include "model/StateIFS.h"
#include "model/LinearModelIFS.h"
#include "model/LocalizationMatrixIFS.h"
#include "model/ObsVector.h"
#include "oops/base/NullModelAux.h"
#include "oops/base/NullObsAux.h"

namespace ifs {

struct IfsTraits {
  typedef ifs::StateIFS               State;
  typedef ifs::ModelIFS               ModelConfiguration;
  typedef ifs::IncrementIFS           Increment;
  typedef ifs::LinearModelIFS         LinearModel;

  typedef oops::NullModelAux          ModelAuxControl;
  typedef oops::NullModelAux          ModelAuxIncrement;

  typedef ifs::AllObs                 ObsOperator;
  typedef ifs::AllObsTraj             ObsOperatorLinearizationTrajectory;
  typedef oops::NullObsAux            ObsAuxControl;
  typedef oops::NullObsAux            ObsAuxIncrement;
  typedef ifs::ObsVector              ObsVector;

  typedef ifs::GomsIFS                ModelAtLocations;
  typedef ifs::LocationsIFS           Locations;

  typedef ifs::LocalizationMatrixIFS  LocalizationMatrix;
};

}  // namespace ifs

#endif  // IFS_MODEL_IFSTRAITS_H_
