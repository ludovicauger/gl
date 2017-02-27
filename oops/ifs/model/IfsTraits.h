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
#include "model/GeometryIFS.h"
#include "model/GomsIFS.h"
#include "model/IncrementIFS.h"
#include "model/LinearModelIFS.h"
#include "model/LocalizationMatrixIFS.h"
#include "model/LocationsIFS.h"
#include "model/ModelBias.h"
#include "model/ModelBiasIncrement.h"
#include "model/ModelBiasCovariance.h"
#include "model/ModelIFS.h"
#include "model/ObsBias.h"
#include "model/ObsBiasIncrement.h"
#include "model/ObsBiasCovariance.h"
#include "model/ObsVector.h"
#include "model/StateIFS.h"

namespace ifs {

struct IfsTraits {
  typedef ifs::GeometryIFS            Geometry;

  typedef ifs::StateIFS               State;
  typedef ifs::ModelIFS               ModelConfiguration;
  typedef ifs::IncrementIFS           Increment;
  typedef ifs::LinearModelIFS         LinearModel;

  typedef ifs::ModelBias              ModelAuxControl;
  typedef ifs::ModelBiasIncrement     ModelAuxIncrement;
  typedef ifs::ModelBiasCovariance    ModelAuxCovariance;

  typedef ifs::AllObs                 ObsOperator;
  typedef ifs::AllObsTraj             ObsOperatorLinearizationTrajectory;
  typedef ifs::ObsVector              ObsVector;

  typedef ifs::ObsBias                ObsAuxControl;
  typedef ifs::ObsBiasIncrement       ObsAuxIncrement;
  typedef ifs::ObsBiasCovariance      ObsAuxCovariance;

  typedef ifs::GomsIFS                ModelAtLocations;
  typedef ifs::LocationsIFS           Locations;

  typedef ifs::LocalizationMatrixIFS  LocalizationMatrix;
};

}  // namespace ifs

#endif  // IFS_MODEL_IFSTRAITS_H_
