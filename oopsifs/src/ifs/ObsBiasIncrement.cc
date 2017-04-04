

#include <iostream>

#include "eckit/exception/Exceptions.h"
#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsBiasIncrement.h"
#include "ifs/IfsFortran.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const eckit::Configuration &) : f90binc_(0) {
  ifs_obs_bias_setup_f90(&f90binc_);
  ASSERT(f90binc_ !=0);
  Log::trace() << "ObsBiasIncrement(const eckit::Configuration &)" << std::endl;

}

// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const ObsBiasIncrement & other, const bool copy) 
  : f90binc_(0) {
  ASSERT(other.f90binc_ !=0);
  ifs_obs_bias_increment_clone_f90(&other.f90binc_,&f90binc_);
  ASSERT(f90binc_ !=0);  
  Log::trace() << "ObsBiasIncrement(const ObsBiasIncrement & other, const bool copy)" << " bool copy=" << copy << std::endl;
}

ObsBiasIncrement::~ObsBiasIncrement(){
  ifs_obs_bias_delete_f90(&f90binc_);
}
// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const ObsBiasIncrement &, const eckit::Configuration &) {
//  ASSERT(0==1); // Do we need this constructor?  
  Log::trace() << "ObsBiasIncrement(const ObsBiasIncrement &, const eckit::Configuration &) NOT IMPLEMENTED" << std::endl;
}


// -----------------------------------------------------------------------------
void ObsBiasIncrement::zero() {
  Log::trace() << "ObsBiasIncrement::zero()" << std::endl;
  ifs_obs_bias_increment_zero_f90(&f90binc_);
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator=(const ObsBiasIncrement & rhs) {
  Log::trace() << "ObsBiasIncrement::operator=" << std::endl;
  ifs_obs_bias_increment_assign_f90(&f90binc_,rhs.toFortran()); 
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator+=(const ObsBiasIncrement & rhs) {
  Log::trace() << "ObsBiasIncrement::operator+=" << std::endl;
  ifs_obs_bias_increment_add_f90(&f90binc_,rhs.toFortran());
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator-=(const ObsBiasIncrement & rhs) {
  Log::trace() << "ObsBiasIncrement::operator-=" << std::endl;
  ifs_obs_bias_increment_sub_f90(&f90binc_,rhs.toFortran());
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator*=(const double fact) {
  Log::trace() << "ObsBiasIncrement::operator*=" << std::endl;
  ifs_obs_bias_increment_mul_scal_f90(&f90binc_,fact);
  return *this;
}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::axpy(const double fact, const ObsBiasIncrement & rhs) {
 Log::trace() << "ObsBiasIncrement::axpy" << std::endl;
  ifs_obs_bias_increment_axpy_f90(&f90binc_, rhs.toFortran(), fact);
}
// -----------------------------------------------------------------------------
double ObsBiasIncrement::dot_product_with(const ObsBiasIncrement & rhs) const {
  Log::trace() << "ObsBiasIncrement::dot_product_with" << std::endl;
  ASSERT(f90binc_ !=0);
  ASSERT(rhs.f90binc_ !=0);
  double zz;
  ifs_obs_bias_increment_dotprod_f90(&f90binc_,rhs.toFortran(),zz);
  Log::trace() << "ObsBiasIncrement::dot_product_with = " << zz << std::endl;
  return zz;
}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::print(std::ostream & os) const {
  Log::trace()  << "ObsBiasIncrement::print." << std::endl;
  ifs_obs_bias_increment_print_f90(&f90binc_);
}
// -----------------------------------------------------------------------------
}  // namespace ifs
