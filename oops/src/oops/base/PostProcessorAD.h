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

#ifndef OOPS_BASE_POSTPROCESSORAD_H_
#define OOPS_BASE_POSTPROCESSORAD_H_

#include <vector>

#include <boost/foreach.hpp>
#include <boost/shared_ptr.hpp>

#include "oops/base/PostBaseAD.h"
#include "oops/base/GeneralizedDepartures.h"

namespace oops {

/// Control model post processing
/*!
 *  This class controls model post processing in the most general sense,
 *  ie all diagnostics computations that do not affect the model integration.
 *  It just calls all the individual processors one by one.
 */

template<typename INCR>
class PostProcessorAD {
  typedef PostBaseAD<INCR> PostBaseAD_;

 public:
  PostProcessorAD() {}
  PostProcessorAD(const PostProcessorAD & pp): processors_(pp.processors_) {}
  ~PostProcessorAD() {}

  void enrollProcessor(PostBaseAD_ * pp) {
    boost::shared_ptr<PostBaseAD_> sp(pp);
    processors_.push_back(sp);
  }

  void enrollProcessor(boost::shared_ptr<PostBaseAD_> pp) {
    if (pp != 0) processors_.push_back(pp);
  }

  void initializeAD(const util::DateTime & bgn, const util::DateTime & end,
                    const util::Duration & step) {
    BOOST_FOREACH(boost::shared_ptr<PostBaseAD_> jp, processors_) {
      jp->initializeAD(bgn, end, step);
    }
  }

  void processAD(INCR & dx) {
    BOOST_FOREACH(boost::shared_ptr<PostBaseAD_> jp, processors_) jp->processAD(dx);
  }

  void finalizeAD() {
    BOOST_FOREACH(boost::shared_ptr<PostBaseAD_> jp, processors_) jp->finalizeAD();
  }

 private:
  std::vector< boost::shared_ptr<PostBaseAD_> > processors_;
  PostProcessorAD operator= (const PostProcessorAD &);
};

}  // namespace oops

#endif  // OOPS_BASE_POSTPROCESSORAD_H_
