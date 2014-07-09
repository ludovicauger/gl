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

#include "model/ObsBiasCovariance.h"

#include "logger/Logger.h"
#include "model/ObsBias.h"
#include "model/ObsBiasIncrement.h"
#include "util/Config.h"
#include "util/asser1.h"

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBiasCovariance::ObsBiasCovariance(const util::Config & conf) {
  ASSERT(conf.empty());
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::multiply(const ObsBiasIncrement & dxin,
                                 ObsBiasIncrement & dxout) const {
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::invMult(const ObsBiasIncrement & dxin,
                                ObsBiasIncrement & dxout) const {
}
// -----------------------------------------------------------------------------
}  // namespace ifs
