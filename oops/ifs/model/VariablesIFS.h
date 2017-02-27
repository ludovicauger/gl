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

#ifndef IFS_MODEL_IFSVARIABLES_H_
#define IFS_MODEL_IFSVARIABLES_H_

#include "model/IfsFortran.h"
#include "oops/base/Variables.h"
#include "util/ObjectCounter.h"

namespace ifs {

/// VariablesIFS class to handle variable lists for IFS model.

class VariablesIFS : private util::ObjectCounter<VariablesIFS> {
 public:
  static const std::string classname() {return "ifs::VariablesIFS";}

  explicit VariablesIFS(const oops::Variables & vars) {
    const util::Config * conf = &vars.config();
    ifs_variables_create_f90(&f90var_, &conf);
  }

  ~VariablesIFS() {ifs_variables_delete_f90(&f90var_);}

  VariablesIFS(const VariablesIFS & other) {
    ifs_variables_clone_f90(&other.f90var_, &f90var_);
  }

  F90vars ** toFortran() {return &f90var_;}
  const F90vars * const * toFortran() const {return &f90var_;}
 private:
  F90vars * f90var_;
};

}   // namespace ifs
#endif  // IFS_MODEL_IFSVARIABLES_H_
