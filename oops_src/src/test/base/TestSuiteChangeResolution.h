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

#ifndef OOPS_TEST_SUITE_CHANGE_RESOLUTION_H_
#define OOPS_TEST_SUITE_CHANGE_RESOLUTION_H_

#include <iostream>
#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_fields_change_resolution) {
  BOOST_TEST_MESSAGE(
      "[MSG] Test fields change of resolution  ");
  std::ostringstream oss;
  State_ x0(state());

  // Setup resolution
  const Config_ resolConfig(getConfig(), "resolution_test");
  Geometry_ resol_test(resolConfig);

  // Change to second resolution and then back to the first
  State_ x1(resol_test, state());
  State_ x2(getResolution(), x1);
  const eckit::LocalConfiguration member(getConfig(), "round_trip");
  x2.write(member);

  Increment_ dx(increment());
  dx.diff(x0,x2);
  double dxdx = dot_product(dx, dx);

  // Report result
  oss << std::setprecision(20) << "[MSG] ||x0-x2|| = " << dxdx;
  BOOST_TEST_MESSAGE(oss.str());
  BOOST_CHECK_SMALL( std::abs(dxdx), 1.0e-10 );
}

}

#endif
