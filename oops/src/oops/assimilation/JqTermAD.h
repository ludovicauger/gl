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

#ifndef OOPS_ASSIMILATION_JQTERMAD_H_
#define OOPS_ASSIMILATION_JQTERMAD_H_

#include <vector>

#include "oops/base/PostBaseAD.h"

namespace oops {
  class DateTime;
  class Duration;
  template<typename MODEL> class Increment4D;

// -----------------------------------------------------------------------------

template <typename MODEL> class JqTermAD : public PostBaseAD<typename MODEL::Increment> {
  typedef typename MODEL::Increment             Increment_;
  typedef Increment4D<MODEL>          Increment4D_;

 public:
  explicit JqTermAD(unsigned, const Increment4D_ &);
  ~JqTermAD() {}

  void clear() {xi_.clear();}

 private:
  void doFirstAD(Increment_ &, const util::DateTime &, const util::Duration &);
  void doProcessingAD(Increment_ &) {}
  void doLastAD(Increment_ &) {}

  const unsigned nsubwin_;
  unsigned current_;
  std::vector<Increment_> xi_;
};

// =============================================================================

template <typename MODEL>
JqTermAD<MODEL>::JqTermAD(unsigned nsub, const Increment4D_ & dx)
  : nsubwin_(nsub), current_(0), xi_()
{
  for (unsigned jsub = 0; jsub < nsubwin_; ++jsub) {
    xi_.push_back(dx[jsub]);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void JqTermAD<MODEL>::doFirstAD(Increment_ & dx, const util::DateTime &,
                                const util::Duration &) {
  if (current_ > 0) {
    dx -= xi_.back();
    xi_.pop_back();
  }
  current_ += 1;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_JQTERMAD_H_
