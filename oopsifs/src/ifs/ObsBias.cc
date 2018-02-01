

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

  ObsBias::ObsBias(const eckit::Configuration & conf) : f90bias_(0), f90bias2_(0) {
  // RS: Note we stick to the naming convention in IfsFortran.h 
  // f90bias will point to an object of type varbc_class in Fortran.
  Log::info() << "ObsBias::ObsBias(const eckit::Configuration & conf)" << std::endl;
  Log::info() << "ObsBias::ObsBias filename " << conf.getString("filename") << std::endl;
  const eckit::Configuration * configc = &conf;
  ifs_obs_bias_setup_f90(f90bias_,&configc);
  obsbias_tcv_setup_f90(f90bias2_,&configc);
  obsbias_tcv_read_f90(f90bias2_,&configc);

  // ASSERT(conf.empty());
}

// -----------------------------------------------------------------------------
  ObsBias::ObsBias(const ObsBias & other, const bool copy) {
  
  Log::info() << "ObsBias::ObsBias(const ObsBias & other, const bool copy)" << "bool copy=" << copy << std::endl; 

  ifs_obs_bias_clone_f90(f90bias_,other.f90bias_);
  obsbias_tcv_clone_f90(f90bias2_,other.f90bias2_);
  if(copy) {
    // VARBC always copied
    obsbias_tcv_copy_f90(f90bias2_,other.f90bias2_);
  }
  Log::info() << "check this copy constructor" << std::endl;
}

ObsBias::~ObsBias() {
  ifs_obs_bias_delete_f90(f90bias_); 
  obsbias_tcv_delete_f90(f90bias2_);
}

// -----------------------------------------------------------------------------
ObsBias & ObsBias::operator+=(const ObsBiasIncrement & dx) {
  Log::info() << "ObsBias & ObsBias::operator+=(const ObsBiasIncrement & dx)" << std::endl;
  ifs_obs_bias_add_increment_f90(f90bias_, dx.toFortran());
  obsbias_tcv_add_increment_f90(f90bias2_, dx.toFortran2());
  return *this;
}

double ObsBias::norm() const  {
  Log::info() << "double ObsBias::norm not implemented yet" << std::endl;
  double zz; 
  zz=0;
  return zz; 
} 
void ObsBias::read(const eckit::Configuration & conf) {
  Log::info() << "void ObsBias::read() start"  << std::endl;
  const eckit::Configuration * configc = &conf;
  // Nothing for VARBC at the moment
  obsbias_tcv_read_f90(f90bias2_,&configc);
}

void ObsBias::write(const eckit::Configuration & conf) const {
  Log::info() << "void ObsBias::write() start"  << std::endl;
  const eckit::Configuration * configc = &conf;
  ifs_obs_bias_write_f90(f90bias_,&configc); 
  obsbias_tcv_write_f90(f90bias2_,&configc);
  Log::info() << "void ObsBias::write() finished" << std::endl;
} 

// -----------------------------------------------------------------------------
void ObsBias::print(std::ostream & os) const {
  //os << "ObsBias::print not implemented yet.";
  ifs_obs_bias_print_f90(f90bias_);
  obsbias_tcv_print_f90(f90bias2_);
}
// -----------------------------------------------------------------------------
}  // namespace ifs

