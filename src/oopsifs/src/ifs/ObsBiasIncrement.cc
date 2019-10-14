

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
  ObsBiasIncrement::ObsBiasIncrement(const eckit::Configuration & conf) : f90binc_(0),f90binc2_(0) {
  Log::info() << "ObsBiasIncrement::ObsBiasIncrement filename " << conf.getString("filename") << std::endl;
  const eckit::Configuration * configc = &conf;
  ifs_obs_bias_increment_setup_f90(f90binc_,&configc);
  ASSERT(f90binc_ !=0);
  obsbias_tcv_increment_setup_f90(f90binc2_,&configc);
  ASSERT(f90binc2_ !=0);
  Log::info() << "ObsBiasIncrement(const eckit::Configuration &)" << std::endl;

}

// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const ObsBiasIncrement & other, const bool copy) 
  : f90binc_(0),f90binc2_(0) {
  ASSERT(other.f90binc_ !=0);
  ifs_obs_bias_increment_clone_f90(f90binc_,other.f90binc_);
  ASSERT(f90binc_ !=0);  
  ASSERT(other.f90binc2_ !=0);
  obsbias_tcv_increment_clone_f90(f90binc2_,other.f90binc2_);
  ASSERT(f90binc2_ !=0);  
  if(copy) {
    // VARBC always copied
    obsbias_tcv_increment_copy_f90(f90binc2_,other.f90binc2_);
  }
  Log::info() << "ObsBiasIncrement(const ObsBiasIncrement & other, const bool copy)" << " bool copy=" << copy << std::endl;
}

ObsBiasIncrement::~ObsBiasIncrement(){
  ifs_obs_bias_increment_delete_f90(f90binc_);
  obsbias_tcv_increment_delete_f90(f90binc2_);
}
// -----------------------------------------------------------------------------
ObsBiasIncrement::ObsBiasIncrement(const ObsBiasIncrement &, const eckit::Configuration &) {
//  ASSERT(0==1); // Do we need this constructor?  
  Log::info() << "ObsBiasIncrement(const ObsBiasIncrement &, const eckit::Configuration &) NOT IMPLEMENTED" << std::endl;
}

void ObsBiasIncrement::diff(const ObsBias & x1, const ObsBias & x2) {
  Log::info() << "ObsBiasIncrement::diff()" << std::endl;
  ifs_obs_bias_increment_diff_f90(f90binc_,x1.toFortran(), x2.toFortran()); 
  obsbias_tcv_increment_diff_f90(f90binc2_,x1.toFortran2(), x2.toFortran2());
} 


// -----------------------------------------------------------------------------
void ObsBiasIncrement::zero() {
  Log::info() << "ObsBiasIncrement::zero()" << std::endl;
  ifs_obs_bias_increment_zero_f90(f90binc_);
  obsbias_tcv_increment_zero_f90(f90binc2_);
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator=(const ObsBiasIncrement & rhs) {
  Log::info() << "ObsBiasIncrement::operator=" << std::endl;
  ifs_obs_bias_increment_assign_f90(f90binc_,rhs.toFortran()); 
  obsbias_tcv_increment_assign_f90(f90binc2_,rhs.toFortran2());
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator+=(const ObsBiasIncrement & rhs) {
  Log::info() << "ObsBiasIncrement::operator+=" << std::endl;
  ifs_obs_bias_increment_add_f90(f90binc_,rhs.toFortran());
  obsbias_tcv_increment_add_f90(f90binc2_,rhs.toFortran2());
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator-=(const ObsBiasIncrement & rhs) {
  Log::info() << "ObsBiasIncrement::operator-=" << std::endl;
  ifs_obs_bias_increment_sub_f90(f90binc_,rhs.toFortran());
  obsbias_tcv_increment_sub_f90(f90binc2_,rhs.toFortran2());
  return *this;
}
// -----------------------------------------------------------------------------
ObsBiasIncrement & ObsBiasIncrement::operator*=(const double fact) {
  Log::info() << "ObsBiasIncrement::operator*=" << std::endl;
  ifs_obs_bias_increment_mul_scal_f90(f90binc_,fact);
  obsbias_tcv_increment_mul_scal_f90(f90binc2_,fact);
  return *this;
}
// -----------------------------------------------------------------------------
void ObsBiasIncrement::axpy(const double fact, const ObsBiasIncrement & rhs) {
 Log::info() << "ObsBiasIncrement::axpy" << std::endl;
  ifs_obs_bias_increment_axpy_f90(f90binc_, rhs.toFortran(), fact);
  obsbias_tcv_increment_axpy_f90(f90binc2_, rhs.toFortran2(), fact);
}
// -----------------------------------------------------------------------------
double ObsBiasIncrement::dot_product_with(const ObsBiasIncrement & rhs) const {
  ASSERT(f90binc_ !=0);
  ASSERT(rhs.f90binc_ !=0);
  ASSERT(f90binc2_ !=0);
  ASSERT(rhs.f90binc2_ !=0);
  double zz,zz2;
  ifs_obs_bias_increment_dotprod_f90(f90binc_,rhs.toFortran(),zz);
  obsbias_tcv_increment_dotprod_f90(f90binc2_,rhs.toFortran2(),zz2);
  zz+=zz2;
  Log::info() << "ObsBiasIncrement::dot_product_with = " << zz2 << zz << std::endl;
  return zz;
}

void ObsBiasIncrement::write(const eckit::Configuration & conf) const {
  Log::info() << "void ObsBiasIncrement::write() start"  << std::endl;
  const eckit::Configuration * configc = &conf;
  ifs_obs_bias_write_f90(f90binc_,&configc); 
  Log::info() << "void ObsBiasIncrement::write() finished" << std::endl;
} 

double ObsBiasIncrement::norm() const {
  Log::info() << "ObsBiasIncrement::norm" << std::endl;
  double zz,zz2;
  ifs_obs_bias_increment_norm_f90(f90binc_,zz);
  obsbias_tcv_increment_norm_f90(f90binc2_,zz2);
  Log::info() << "ObsBiasIncrement::norm = " << zz << zz2 << std::endl;
  zz+=zz2;
  return zz;
}



// -----------------------------------------------------------------------------
void ObsBiasIncrement::print(std::ostream & os) const {
  Log::info()  << "ObsBiasIncrement::print." << std::endl;
  ifs_obs_bias_increment_print_f90(f90binc_);
  obsbias_tcv_increment_print_f90(f90binc2_);
}
// -----------------------------------------------------------------------------
}  // namespace ifs
