#ifndef IFS_IFSVARIABLES_H_
#define IFS_IFSVARIABLES_H_

#include <string>

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"
#include "ifs/IfsFortran.h"
#include "util/ObjectCounter.h"
#include "util/Logger.h"

using oops::Log;

namespace ifs {

/// VariablesIFS class to handle variable lists for IFS model.

class VariablesIFS : private util::ObjectCounter<VariablesIFS> {
 public:
  static const std::string classname() {return "ifs::VariablesIFS";}

  explicit VariablesIFS(const eckit::Configuration & conf) {
    Log::debug() << "VariablesIFS: conf is:" << conf << std::endl;
    ASSERT(conf.has("variables"));
    const eckit::Configuration * pconf = &conf;
    ifs_variables_create_f90(f90var_, &pconf);
  }

  explicit VariablesIFS(const int ictl, const int ilin = 0) {
    Log::debug() << "VariablesIFS: ictl = " << ictl << ", ilin = " << ilin << std::endl;
    ifs_variables_setup_f90(f90var_, ictl, ilin);
  }

  ~VariablesIFS() {ifs_variables_delete_f90(f90var_);}

  VariablesIFS(const VariablesIFS & other) {
    ifs_variables_clone_f90(f90var_, other.f90var_);
  }

  const int & toFortran() const {return f90var_;}

  friend std::ostream & operator<< (std::ostream & os, const VariablesIFS & var) {
    var.print(os); return os;
  }

 private:
  void print(std::ostream &) const{
  // Changed to use logger, ignores os
  Log::info() << "VariablesIFS keynumber: " << f90var_ << std::endl ;
  //  os << *fields_;
};
  int f90var_;
};

}   // namespace ifs
#endif  // IFS_IFSVARIABLES_H_
