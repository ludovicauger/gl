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

#ifndef OOPS_BASE_ACCUMULATOR_H_
#define OOPS_BASE_ACCUMULATOR_H_

#include "oops/base/Variables.h"
#include "util/DateTime.h"

namespace oops {

// -----------------------------------------------------------------------------

template <typename MODEL, typename ACC, typename FLDS> class Accumulator : public ACC {
  typedef typename MODEL::Geometry              Geometry_;
 public:
  explicit Accumulator(const Geometry_ & resol, const Variables & vars,
                       const util::DateTime & vt)
    : ACC(resol, vars, vt) {ACC::zero();}
  ~Accumulator() {}

  void accumul(const double & zz, const FLDS & xx) {ACC::accumul(zz, xx);}
};

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_ACCUMULATOR_H_
