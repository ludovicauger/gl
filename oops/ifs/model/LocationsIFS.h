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

#ifndef IFS_MODEL_IFSLOCATIONS_H_
#define IFS_MODEL_IFSLOCATIONS_H_

#include "model/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace ifs {

/// LocationsIFS class to handle locations for IFS model.

class LocationsIFS : private util::ObjectCounter<LocationsIFS> {
 public:
  static const std::string classname() {return "ifs::LocationsIFS";}

  explicit LocationsIFS(F90locs * ploc) {f90loc_ = ploc;}
  ~LocationsIFS() {ifs_locations_delete_f90(&f90loc_);}

  int nobs() const {
    int nobs;
    ifs_locations_nobs_f90(&f90loc_, nobs);
    return nobs;
  }

  F90locs ** toFortran() {return &f90loc_;}
  const F90locs * const * toFortran() const {return &f90loc_;}
 private:
  F90locs * f90loc_;
};

}  // namespace ifs
#endif  // IFS_MODEL_IFSLOCATIONS_H_
