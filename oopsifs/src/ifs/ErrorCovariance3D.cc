
#include "ifs/ErrorCovariance3D.h"

#include "ifs/FieldsIFS.h"
#include "ifs/IfsFortran.h"
#include "ifs/GeometryIFS.h"
#include "ifs/IncrementIFS.h"
#include "ifs/IncrModCtlVecIFS.h"
#include "ifs/StateIFS.h"
#include "ifs/VariablesIFS.h"
#include "eckit/config/Configuration.h"
#include "util/Logger.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

ErrorCovariance3D::ErrorCovariance3D(const GeometryIFS & resol, const VariablesIFS & cvars,
                                     const eckit::Configuration & conf, const StateIFS & xb)
  : ctrlvars_(cvars), config_(conf), xb_(xb)
{
  time_ = util::DateTime(conf.getString("date"));
  const eckit::Configuration * configc = &conf;
  ifs_error_covariance_3d_setup_f90(ftnSelf_, &configc, resol.toFortran());
  Log::trace() << "ErrorCovariance3D created" << std::endl;
}

// -----------------------------------------------------------------------------

ErrorCovariance3D::~ErrorCovariance3D() {
  ifs_error_covariance_3d_delete_f90(ftnSelf_);
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::linearize(const StateIFS & fg, const GeometryIFS & resol) {
  geom_.reset(new GeometryIFS(resol));
  const eckit::Configuration * configc = &config_;
  //StateIFS fgtmp(fg);
  fglr_.reset(new StateIFS(resol,fg));
  //StateIFS xbtmp(xb_);
  xblr_.reset(new StateIFS(resol,xb_));
  ifs_error_covariance_3d_linearize_f90(ftnSelf_, xblr_->toFortran(),fglr_->toFortran(), geom_->toFortran(), &configc);
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::multiply(const IncrementIFS & dxin, IncrementIFS & dxout) const {
  ifs_error_covariance_3d_mult_f90(ftnSelf_, dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::inverseMultiply(const IncrementIFS & dxin, IncrementIFS & dxout) const {
  ifs_error_covariance_3d_invmult_f90(ftnSelf_, dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------
void ErrorCovariance3D::multiplySqrt(const IncrModCtlVecIFS & dv, IncrementIFS & dx) const {

  ifs_error_covariance_3d_mult_sqrt_f90(ftnSelf_, dv.toFortran(),dx.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::multiplySqrtTrans(const IncrementIFS & dx,
                                          IncrModCtlVecIFS & dv) const {
  ifs_error_covariance_3d_mult_sqrt_trans_f90(ftnSelf_, dx.toFortran(),dv.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::randomize(IncrementIFS & dx) const {
  //  IncrementIFS dy(dx);
  //dy.random();
  ifs_error_covariance_3d_randomize_f90(ftnSelf_, dx.toFortran());
  //this->multiply(dy,dx);
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::print(std::ostream & os) const {
  os << "ErrorCovariance3D::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
