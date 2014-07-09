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

#ifndef OOPS_BASE_TRAJSAVER_H_
#define OOPS_BASE_TRAJSAVER_H_

#include <boost/ptr_container/ptr_vector.hpp>
#include <memory>

#include "oops/base/PostBase.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// Save trajectory during forecast run.

template <typename MODEL>
class TrajSaver : public PostBase< typename MODEL::State > {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::LinearModel           LinearModel_;
  typedef typename MODEL::ModelAuxControl       ModelAux_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:

  TrajSaver(const util::Config &, const Geometry_ &,
            const util::Config &, const util::Config &, const ModelAux_ &);
  ~TrajSaver() {}

  std::auto_ptr< boost::ptr_vector<LinearModel_> > releaseTLM();

 private:
  const Geometry_    resol_;
  const util::Config tlConf_;
  const ModelConfig_ lrModel_;
  const ModelAux_    lrBias_;
  boost::ptr_vector<LinearModel_> tlm_;
  LinearModel_ * subtlm_;

  void doProcessing(const State_ &);
  void doInitialize(const State_ &, const util::DateTime &, const util::Duration &);
  void doFinalize(const State_ &);
};

// ====================================================================================

template <typename MODEL>
TrajSaver<MODEL>::TrajSaver(const util::Config & conf, const Geometry_ & resol,
                            const util::Config & tlConf, const util::Config & lrConf,
                            const ModelAux_ & bias):
  PostBase<State_>(conf),
  resol_(resol), tlConf_(tlConf), lrModel_(resol, lrConf), lrBias_(bias, resol),
  tlm_(), subtlm_(0)
{}
// -----------------------------------------------------------------------------
template <typename MODEL>
void TrajSaver<MODEL>::doInitialize(const State_ &,
                                    const util::DateTime &, const util::Duration &) {
  subtlm_ = new LinearModel_(resol_, tlConf_, lrModel_);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void TrajSaver<MODEL>::doProcessing(const State_ & xx) {
  ASSERT(subtlm_ != 0);
  subtlm_->setTrajectory(xx, lrBias_);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void TrajSaver<MODEL>::doFinalize(const State_ &) {
  tlm_.push_back(subtlm_);
  subtlm_ = 0;
}
// -----------------------------------------------------------------------------
template <typename MODEL>
std::auto_ptr< boost::ptr_vector<typename MODEL::LinearModel> >
TrajSaver<MODEL>::releaseTLM() {
  ASSERT(subtlm_ == 0);
  return tlm_.release();
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_TRAJSAVER_H_
