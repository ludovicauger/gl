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

#ifndef OOPS_BASE_POSTPROCESSOR_H_
#define OOPS_BASE_POSTPROCESSOR_H_

#include <vector>

#include <boost/foreach.hpp>
#include <boost/shared_ptr.hpp>

#include "oops/base/PostBase.h"

namespace oops {

/// Control model post processing
/*!
 *  This class controls model post processing in the most general sense,
 *  ie all diagnostics computations that do not affect the model integration.
 *  It just calls all the individual processors one by one.
 */

template<typename FLDS>
class PostProcessor {
  typedef PostBase<FLDS> PostBase_;
 public:
  PostProcessor() {}
  PostProcessor(const PostProcessor & pp): processors_(pp.processors_) {}
  ~PostProcessor() {}

  void enrollProcessor(PostBase_ * pp) {
    if (pp != 0) {
      boost::shared_ptr<PostBase_> sp(pp);
      processors_.push_back(sp);
    }
  }

  void enrollProcessor(boost::shared_ptr<PostBase_> pp) {
    if (pp != 0) processors_.push_back(pp);
  }

  void initialize(const FLDS & xx, const util::DateTime & end,
                  const util::Duration & step) {
    BOOST_FOREACH(boost::shared_ptr<PostBase_> jp, processors_)
      jp->initialize(xx, end, step);
  }

  void process(const FLDS & xx) {
    BOOST_FOREACH(boost::shared_ptr<PostBase_> jp, processors_) jp->process(xx);
  }

  void finalize(const FLDS & xx) {
    BOOST_FOREACH(boost::shared_ptr<PostBase_> jp, processors_) jp->finalize(xx);
  }

 private:
  std::vector< boost::shared_ptr<PostBase_> > processors_;
  PostProcessor operator= (const PostProcessor &);
};

}  // namespace oops

#endif  // OOPS_BASE_POSTPROCESSOR_H_
