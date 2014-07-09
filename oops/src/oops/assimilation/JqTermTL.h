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

#ifndef OOPS_ASSIMILATION_JQTERMTL_H_
#define OOPS_ASSIMILATION_JQTERMTL_H_

#include <vector>

#include "oops/base/PostBaseTL.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {
  template<typename MODEL> class Increment4D;

// -----------------------------------------------------------------------------

template <typename MODEL> class JqTermTL : public PostBaseTL<typename MODEL::Increment> {
  typedef typename MODEL::Increment             Increment_;
  typedef Increment4D<MODEL>          Increment4D_;

 public:
  explicit JqTermTL(unsigned nsub) : mxi_(), nsubwin_(nsub) {}
  ~JqTermTL() {}

  void computeModelErrorTL(Increment4D_ &);

  GeneralizedDepartures * releaseOutputFromTL() {return 0;}

 private:
  void doInitializeTL(const Increment_ &, const util::DateTime &,
                      const util::Duration &) {}
  void doProcessingTL(const Increment_ &) {}
  void doFinalizeTL(const Increment_ &);

  std::vector<Increment_> mxi_;
  const unsigned nsubwin_;
};

// =============================================================================

template <typename MODEL>
void JqTermTL<MODEL>::doFinalizeTL(const Increment_ & dx) {
  if (mxi_.size() < nsubwin_ - 1) mxi_.push_back(dx);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void JqTermTL<MODEL>::computeModelErrorTL(Increment4D_ & dx) {
// Compute x_i - M(x_{i-1})
  for (unsigned jsub = 1; jsub < nsubwin_; ++jsub) {
    dx[jsub] -= mxi_[jsub-1];
    LOG(Info) << "CostJbJq: x_" << jsub << " - M(x_" << jsub-1 << ")" << dx[jsub];
  }
  mxi_.clear();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_JQTERMTL_H_
