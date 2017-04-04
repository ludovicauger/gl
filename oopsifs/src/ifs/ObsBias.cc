

#include <iostream>
#include <sstream>
#include <string>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/IfsFortran.h"
#include "ifs/ObsBiasIncrement.h"
#include "ifs/ObsBias.h"


using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

ObsBias::ObsBias(const eckit::Configuration & conf) : f90bias_(0) {
  // RS: Note we stick to the naming convention in IfsFortran.h 
  // f90bias will point to an object of type varbc_class in Fortran.
  Log::trace() << "ObsBias::ObsBias(const eckit::Configuration & conf)" << std::endl;
  ifs_obs_bias_setup_f90(&f90bias_);

  // ASSERT(conf.empty());
}

// -----------------------------------------------------------------------------
ObsBias::ObsBias(const ObsBias & other, const bool copy) {
  Log::trace() << "ObsBias::ObsBias(const ObsBias & other, const bool copy)" << "bool copy=" << copy << std::endl; 

  ifs_obs_bias_increment_clone_f90(&other.f90bias_,&f90bias_);
  Log::trace() << "check this copy constructor" << std::endl;
}

ObsBias::~ObsBias() {
  ifs_obs_bias_delete_f90(&f90bias_); 
}

// -----------------------------------------------------------------------------
ObsBias & ObsBias::operator+=(const ObsBiasIncrement & dx) {
  Log::trace() << "ObsBias & ObsBias::operator+=(const ObsBiasIncrement & dx)" << std::endl;
  Log::trace() << "ObsBias::operator+=Not implemented yet" << std::endl;
  return *this;
}
// -----------------------------------------------------------------------------
void ObsBias::print(std::ostream & os) const {
  //os << "ObsBias::print not implemented yet.";
  ifs_obs_bias_increment_print_f90(&f90bias_);
}
// -----------------------------------------------------------------------------
}  // namespace ifs

