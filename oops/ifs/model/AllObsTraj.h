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

#ifndef IFS_MODEL_ALLOBSTRAJ_H_
#define IFS_MODEL_ALLOBSTRAJ_H_

#include "model/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace ifs {

/// AllObsTraj class to handle trajectory for IFS obs operator

class AllObsTraj : private util::ObjectCounter<AllObsTraj> {
 public:
  static const std::string classname() {return "ifs::AllObsTraj";}

  AllObsTraj() {ifs_obstraj_create_f90(&gom5_);}
  ~AllObsTraj() {ifs_obstraj_delete_f90(&gom5_);}

  F90otra ** toFortran() {return &gom5_;}
  const F90otra * const * toFortran() const {return &gom5_;}
 private:
  F90otra * gom5_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODEL_ALLOBSTRAJ_H_
