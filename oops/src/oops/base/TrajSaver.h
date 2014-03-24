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

#include "oops/base/Geometry.h"
#include "oops/base/PostBase.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// Save trajectory during forecast run.

template <typename MODEL>
class TrajSaver : public PostBase< typename MODEL::State > {
  typedef typename MODEL::LinearModel           LinearModel_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:

  TrajSaver(const util::Config &, const Geometry &,
            const util::Config &, const util::Config &);
  ~TrajSaver() {}

  std::auto_ptr< boost::ptr_vector<LinearModel_> > releaseTLM();

 private:
  const Geometry resol_;
  const util::Config tlConf_;
  boost::ptr_vector<LinearModel_> tlm_;
  LinearModel_ * current_;
  boost::shared_ptr<const ModelConfig_> model_;

  void doProcessing(const State_ &);
  void doInitialize(const util::DateTime &, const util::DateTime &,
                    const util::Duration &);
  void doFinalize();
};

// ====================================================================================

template <typename MODEL>
TrajSaver<MODEL>::TrajSaver(const util::Config & conf, const Geometry & resol,
                            const util::Config & tlConf, const util::Config & lrConf):
  PostBase<State_>(conf),
  resol_(resol), tlConf_(tlConf), tlm_(), current_(0),
  model_(new ModelConfig_(resol, lrConf))
{}
// -----------------------------------------------------------------------------
template <typename MODEL>
void TrajSaver<MODEL>::doInitialize(const util::DateTime &,
                                    const util::DateTime &,
                                    const util::Duration &) {
  current_ = new LinearModel_(resol_, tlConf_, model_);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void TrajSaver<MODEL>::doProcessing(const State_ & xx) {
  ASSERT(current_ != 0);
  current_->setTrajectory(xx);
}
// -----------------------------------------------------------------------------
template <typename MODEL>
void TrajSaver<MODEL>::doFinalize() {
  tlm_.push_back(current_);
  current_ = 0;
}
// -----------------------------------------------------------------------------
template <typename MODEL>
std::auto_ptr< boost::ptr_vector<typename MODEL::LinearModel> >
  TrajSaver<MODEL>::releaseTLM()
{
  ASSERT(current_ == 0);
  return tlm_.release();
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_TRAJSAVER_H_
