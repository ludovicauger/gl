

#include "eckit/config/Configuration.h"
#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"
#include "ifs/ObsBias.h"
#include "ifs/ObsBiasIncrement.h"
#include "ifs/ObsBiasCtlVec.h"
#include "ifs/IfsFortran.h"
#include "ifs/ObsBiasCovariance.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------
  ObsBiasCovariance::ObsBiasCovariance(const eckit::Configuration & conf) 
    : conf_(0),f90obias_cov_(0),f90obias_cov2_(0) 
  {
  Log::info() << "ObsBiasCovariance::ObsBiasCovariance(const eckit::Configuration & conf)" << std::endl;
  conf_.reset(new eckit::LocalConfiguration(conf));
  Log::info() << "ObsBiasCovariance::ObsBiasCovariance filename " << conf_->getString("filename") << std::endl;
  const eckit::Configuration * configc = &conf;
  ifs_obs_bias_covariance_setup_f90(f90obias_cov_, &configc);
  obsbias_tcv_covariance_setup_f90(f90obias_cov2_, &configc);
}
// -----------------------------------------------------------------------------
  ObsBiasCovariance::~ObsBiasCovariance() {
    ifs_obs_bias_covariance_delete_f90(f90obias_cov_);
    obsbias_tcv_covariance_delete_f90(f90obias_cov2_);
}
 
// -----------------------------------------------------------------------------
void ObsBiasCovariance::linearize(const ObsBias & obias) {
 Log::info() << "ObsBiasCovariance::linearize NOT IMPLEMENTED" << std::endl; 
}

// -----------------------------------------------------------------------------
  void ObsBiasCovariance::update(const ObsBias & obias,const eckit::Configuration & conf) {
  Log::info() << "ObsBiasCovariance::update" << std::endl; 
  conf_.reset(new eckit::LocalConfiguration(conf));
  Log::info() << "ObsBiasCovariance::update filename " << conf_->getString("filename") << std::endl;
  const eckit::Configuration * configc = &conf;
  ifs_obs_bias_covariance_delete_f90(f90obias_cov_);
  ifs_obs_bias_covariance_setup_f90(f90obias_cov_, &configc);
  Log::info() << "ObsBiasCovariance::update done" << std::endl; 
}

// -----------------------------------------------------------------------------
void ObsBiasCovariance::multiply(const ObsBiasIncrement & dxin, ObsBiasIncrement & dxout) const {
   Log::info() << "ObsBiasCovariance::multiply" << std::endl; 
   ifs_obs_bias_covariance_mult_f90(f90obias_cov_,dxin.toFortran(), dxout.toFortran());
   obsbias_tcv_covariance_mult_f90(f90obias_cov2_,dxin.toFortran2(), dxout.toFortran2());
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::inverseMultiply(const ObsBiasIncrement & dxin, ObsBiasIncrement & dxout) const {
   Log::info() << "ObsBiasCovariance::inverseMultiply" << std::endl; 
  ASSERT( dxin.toFortran() !=0);
  ASSERT( dxout.toFortran() !=0);
  ASSERT( dxin.toFortran2() !=0);
  ASSERT( dxout.toFortran2() !=0);
  ifs_obs_bias_covariance_invmult_f90(f90obias_cov_,dxin.toFortran(), dxout.toFortran());
  obsbias_tcv_covariance_invmult_f90(f90obias_cov2_,dxin.toFortran2(), dxout.toFortran2());
}

// -----------------------------------------------------------------------------
void ObsBiasCovariance::multiplySqrt(const ObsBiasCtlVec & dvin, ObsBiasIncrement & dxout) const {
   Log::info() << "ObsBiasCovariance::multiplySqrt" << std::endl; 
   ifs_obs_bias_covariance_mult_sqrt_f90(f90obias_cov_,dvin.toFortran(), dxout.toFortran());
   obsbias_tcv_covariance_mult_sqrt_f90(f90obias_cov2_,dvin.toFortran2(), dxout.toFortran2());
}
// -----------------------------------------------------------------------------
  void ObsBiasCovariance::multiplySqrtTrans(const ObsBiasIncrement & dxin, ObsBiasCtlVec & dvout) const {
   Log::info() << "ObsBiasCovariance::multiplySqrtTrans" << std::endl; 
   ifs_obs_bias_covariance_mult_sqrt_trans_f90(f90obias_cov_, dxin.toFortran(), dvout.toFortran());
   obsbias_tcv_covariance_mult_sqrt_trans_f90(f90obias_cov2_, dxin.toFortran2(), dvout.toFortran2());
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::print(std::ostream & os) const {
  os << "ObsBiasCovariance::print not implemented yet.";
}
// -----------------------------------------------------------------------------
void ObsBiasCovariance::randomize(ObsBiasIncrement & dx) const {
 Log::trace() << "ObsBiasCovariance::randomize" << std::endl;
   ifs_obs_bias_covariance_param_randomize_f90(f90obias_cov_, dx.toFortran());
}

}  // namespace ifs
