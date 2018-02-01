/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#include "ifs/IncrEnsCtlVecIFS.h"

#include <algorithm>
#include <string>

#include "eckit/config/LocalConfiguration.h"
#include "ifs/LocalizationMatrixIFS.h"
#include "ifs/GeometryIFS.h"
#include "util/DateTime.h"
#include "util/Logger.h"

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------
/// Constructor, destructor
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS::IncrEnsCtlVecIFS (const GeometryIFS & resol, 
                                  const LocalizationMatrixIFS & loc)
  : ctlvec_(0)
{
  Log::trace() << "IncrEnsCtlVecIFS constructed." << std::endl;
}
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS::IncrEnsCtlVecIFS(const GeometryIFS & resol, 
                                 const LocalizationMatrixIFS & loc,
                                 const IncrEnsCtlVecIFS & other)
  : ctlvec_(0)
{
  Log::trace() << "IncrEnsCtlVecIFS constructed from other." << std::endl;
}
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS::IncrEnsCtlVecIFS(const IncrEnsCtlVecIFS & other, const bool copy)
  : ctlvec_(0)
{
  Log::trace() << "IncrEnsCtlVecIFS copy-created." << std::endl;
}
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS::~IncrEnsCtlVecIFS() {
  ctlvec_=0;
  Log::trace() << "IncrEnsCtlVecIFS destructed" << std::endl;
}
// -----------------------------------------------------------------------------
// -----------------------------------------------------------------------------
/// Basic operators
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS & IncrEnsCtlVecIFS::operator=(const IncrEnsCtlVecIFS & rhs) {

  return *this;
}
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS & IncrEnsCtlVecIFS::operator+=(const IncrEnsCtlVecIFS & dx) {

  return *this;
}
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS & IncrEnsCtlVecIFS::operator-=(const IncrEnsCtlVecIFS & dx) {
 
  return *this;
}
// -----------------------------------------------------------------------------
IncrEnsCtlVecIFS & IncrEnsCtlVecIFS::operator*=(const double & zz) {
  //  *ctlvec_ *= zz;
  return *this;
}
// -----------------------------------------------------------------------------
void IncrEnsCtlVecIFS::zero() {
  // ctlvec_->zero();
}
// -----------------------------------------------------------------------------
void IncrEnsCtlVecIFS::axpy(const double & zz, const IncrEnsCtlVecIFS & dx,
                       const bool check) {
  //ctlvec_->axpy(zz, *dx.ctlvec_);
}
// -----------------------------------------------------------------------------
//void IncrEnsCtlVecIFS::schur_product_with(const IncrEnsCtlVecIFS & dx) {
//  //ctlvec_->schur_product_with(*dx.ctlvec_);
//}
// -----------------------------------------------------------------------------
double IncrEnsCtlVecIFS::dot_product_with(const IncrEnsCtlVecIFS & other) const {
  double zz;
  zz=0.0;
  return zz;
  //return dot_product(*ctlvec_, *other.ctlvec_);
}
// -----------------------------------------------------------------------------
void IncrEnsCtlVecIFS::random() {
  //ctlvec_->random();
}
// -----------------------------------------------------------------------------
/// I/O and diagnostics
// -----------------------------------------------------------------------------
void IncrEnsCtlVecIFS::read(const eckit::Configuration & files) {
  //ctlvec_->read(files);
}
// -----------------------------------------------------------------------------
void IncrEnsCtlVecIFS::write(const eckit::Configuration & files) const {
  //ctlvec_->write(files);
}
// -----------------------------------------------------------------------------
void IncrEnsCtlVecIFS::print(std::ostream & os) const {
  os << ctlvec_;
}
// -----------------------------------------------------------------------------

}  // namespace ifs
