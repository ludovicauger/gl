
#include "ifs/ErrorCovariance3D.h"

#include "ifs/FieldsIFS.h"
#include "ifs/IfsFortran.h"
#include "ifs/GeometryIFS.h"
#include "ifs/IncrementIFS.h"
#include "ifs/StateIFS.h"
#include "ifs/VariablesIFS.h"
#include "eckit/config/Configuration.h"
#include "util/Logger.h"

using oops::Log;

// -----------------------------------------------------------------------------
namespace ifs {
// -----------------------------------------------------------------------------

ErrorCovariance3D::ErrorCovariance3D(const GeometryIFS & resol, const VariablesIFS & cvars,
                                     const eckit::Configuration & conf, const StateIFS & bg)
  : ctrlvars_(cvars), config_(conf)
{
  time_ = util::DateTime(conf.getString("date"));
  const eckit::Configuration * configc = &conf;
  ifs_error_covariance_3d_setup_f90(&ftnSelf_, &configc, resol.toFortran(), bg.toFortran());
  Log::trace() << "ErrorCovariance3D created" << std::endl;
}

// -----------------------------------------------------------------------------

ErrorCovariance3D::~ErrorCovariance3D() {
  ifs_error_covariance_3d_delete_f90(&ftnSelf_);
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::linearize(const StateIFS & fg, const GeometryIFS & resol) {
  geom_.reset(new GeometryIFS(resol));
  const eckit::Configuration * configc = &config_;
  ifs_error_covariance_3d_linearize_f90(&ftnSelf_, fg.toFortran(), geom_->toFortran(), &configc);
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::multiply(const IncrementIFS & dxin, IncrementIFS & dxout) const {
  ifs_error_covariance_3d_mult_f90(&ftnSelf_, dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::inverseMultiply(const IncrementIFS & dxin, IncrementIFS & dxout) const {
  ifs_error_covariance_3d_invmult_f90(&ftnSelf_, dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::randomize(IncrementIFS & dx) const {
  ifs_error_covariance_3d_randomize_f90(&ftnSelf_, dx.toFortran());
}

// -----------------------------------------------------------------------------

void ErrorCovariance3D::print(std::ostream & os) const {
  os << "ErrorCovariance3D::print not implemented yet.";
}

// -----------------------------------------------------------------------------

}  // namespace ifs
