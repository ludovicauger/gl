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

#ifndef OOPS_ASSIMILATION_JQTERM_H_
#define OOPS_ASSIMILATION_JQTERM_H_

#include <vector>

#include "oops/assimilation/Increment4D.h"
#include "oops/assimilation/State4D.h"
#include "oops/base/PostBase.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

// -----------------------------------------------------------------------------

template <typename MODEL> class JqTerm : public PostBase<typename MODEL::State> {
  typedef typename MODEL::State                 State_;
  typedef Increment4D<MODEL>    Increment4D_;
  typedef State4D<MODEL>        State4D_;

 public:
  explicit JqTerm(unsigned nsub) : mxi_(), nsubwin_(nsub) {}
  ~JqTerm() {}

  void linearize() {}
  void computeModelError(const State4D_ &, Increment4D_ &);

 private:
  void doInitialize(const State_ &, const util::DateTime &, const util::Duration &) {}
  void doProcessing(const State_ &) {}
  void doFinalize(const State_ &);

  std::vector<State_> mxi_;
  const unsigned nsubwin_;
};

// =============================================================================

template <typename MODEL>
void JqTerm<MODEL>::doFinalize(const State_ & xx) {
  if (mxi_.size() < nsubwin_ - 1) mxi_.push_back(xx);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void JqTerm<MODEL>::computeModelError(const State4D_ & fg, Increment4D_ & dx) {
// Compute x_i - M(x_{i-1})
  for (unsigned jsub = 1; jsub < nsubwin_; ++jsub) {
    dx[jsub].diff(fg[jsub], mxi_[jsub-1]);
    LOG(Info) << "CostJbJq: x_" << jsub << " - M(x_" << jsub-1 << ")" << dx[jsub];
  }
  mxi_.clear();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_JQTERM_H_
