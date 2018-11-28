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

#ifndef OOPS_TEST_SUITE_B_H_
#define OOPS_TEST_SUITE_B_H_

#include <iostream>
#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_b_randomize) {
  BOOST_TEST_MESSAGE(
      "Test B randomize ");
  std::ostringstream oss;
  State_ xx(state());
  Increment_ dx(increment());

  B().randomize(dx);
  xx += dx;
  const eckit::LocalConfiguration member(getConfig(), "member");
  xx.write(member);

  // Report result
  double dxdx = dot_product(dx, dx);
  oss << std::setprecision(20) << "||dx|| = " << dxdx;
  BOOST_TEST_MESSAGE(oss.str());
  checkResult(dxdx, "expected_norm");
}

}

#endif
