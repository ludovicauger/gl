#ifndef IFS_IFSTRAITS_H_
#define IFS_IFSTRAITS_H_

#include "ifs/AllObs.h"
#include "ifs/AllObsTLAD.h"
#include "ifs/ErrorCovariance3D.h"
#include "ifs/GeometryIFS.h"
#include "ifs/GomsIFS.h"
#include "ifs/IncrementIFS.h"
#include "ifs/IncrEnsCtlVecIFS.h"
#include "ifs/IncrModCtlVecIFS.h"
#include "ifs/LocalizationMatrixIFS.h"
#include "ifs/LocationsIFS.h"
#include "ifs/ModelBias.h"
#include "ifs/ModelBiasIncrement.h"
#include "ifs/ModelBiasCovariance.h"
#include "ifs/ModelIFS.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsBiasIncrement.h"
#include "ifs/ObsBiasCovariance.h"
#include "ifs/ObsBiasCtlVec.h"
#include "ifs/ObsSpaceODB.h"
#include "ifs/ObsVector.h"
#include "ifs/StateIFS.h"
#include "ifs/VariablesIFS.h"
#include "ifs/FullPosIFS.h"
#include "ifs/InterpolatorIFS.h"

namespace ifs {

struct IfsTraits {
  static std::string name() {return "IFS";}

  typedef ifs::GeometryIFS            Geometry;
  typedef ifs::VariablesIFS           Variables;

  typedef ifs::StateIFS               State;
  typedef ifs::ModelIFS               Model;
  typedef ifs::IncrementIFS           Increment;
  typedef ifs::IncrEnsCtlVecIFS       IncrEnsCtlVec;
  typedef ifs::IncrModCtlVecIFS       IncrModCtlVec;
  typedef ifs::ErrorCovariance3D      Covariance;

  typedef ifs::ModelBias              ModelAuxControl;
  typedef ifs::ModelBiasIncrement     ModelAuxIncrement;
  typedef ifs::ModelBiasCovariance    ModelAuxCovariance;

  typedef ifs::ObsSpaceODB            ObsSpace;
  typedef ifs::AllObs                 ObsOperator;
  typedef ifs::AllObsTLAD             LinearObsOperator;
  typedef ifs::ObsVector              ObsVector;

  typedef ifs::ObsBias                ObsAuxControl;
  typedef ifs::ObsBiasCtlVec          ObsAuxCtlVec;
  typedef ifs::ObsBiasIncrement       ObsAuxIncrement;
  typedef ifs::ObsBiasCovariance      ObsAuxCovariance;

  typedef ifs::GomsIFS                ModelAtLocations;
  typedef ifs::LocationsIFS           Locations;

  typedef ifs::LocalizationMatrixIFS  LocalizationMatrix;
  typedef ifs::FullPosIFS             PostProcessor;
  typedef ifs::InterpolatorIFS        Interpolator;

};


}  // namespace ifs

#endif  // IFS_IFSTRAITS_H_
