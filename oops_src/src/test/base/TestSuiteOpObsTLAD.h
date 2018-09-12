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

#ifndef OOPS_TEST_SUITE_OP_OBS_TLAD_H_
#define OOPS_TEST_SUITE_OP_OBS_TLAD_H_

#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>
#include <cmath>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(traj_from_model) {
  std::ostringstream oss;
  BOOST_TEST_MESSAGE(
        "[MSG] Test observation operator adjoint ");

  State_ xx(state());
  boost::shared_ptr<Observations_> H_x = Hmult(xx, true);

  // Call H_tl
  Increment_ dx1(increment());
  randomize (dx1);
  boost::shared_ptr<Departures_> dy1 = Hmult(dx1);

  // Call H_ad
  Increment_ dx2(dx1);
  dx2.zero();
  boost::shared_ptr<Departures_> dy2(new Departures_(*dy1));
  randomize (*dy2);

  Htmult(dy2, dx2);
  xx += dx2;

  // Check result
  double dx1dx2 = dot_product(dx1, dx2);
  double dy1dy2 = dot_product(*dy1, *dy2);
  double s = (dx1dx2 - dy1dy2) / (dx1dx2 + dy1dy2) * 2.0;

  oss << std::setprecision(20) << "[MSG] dx1.dx2 = " << dx1dx2 << " dy1.dy2 = " << dy1dy2 << " diff = " << (dx1dx2-dy1dy2);
  BOOST_TEST_MESSAGE(oss.str());

  if ( std::abs(s) < 1.0e-10 ) {
    BOOST_TEST_MESSAGE("[MSG] ------------- OK ---------------");
  } else {
    BOOST_TEST_MESSAGE("[MSG] ||||||||||||| KO |||||||||||||||");
  }
  BOOST_CHECK_SMALL( std::abs(s), 1.0e-10 );
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(traj_from_file) {
  std::ostringstream oss;
  State_ xx(state());
  boost::shared_ptr<Observations_> H_x = Hmult3D(xx, true);

  // Call H_tl
  Increment_ dx1(increment());
  randomize (dx1);
  boost::shared_ptr<Departures_> dy1 = Hmult3D(dx1);

  // Call H_ad
  Increment_ dx2(dx1);
  dx2.zero();
  boost::shared_ptr<Departures_> dy2(new Departures_(*dy1));
  randomize (*dy2);

  Htmult3D(dy2, dx2);
  xx += dx2;

  // Check result
  double dx1dx2 = dot_product(dx1, dx2);
  double dy1dy2 = dot_product(*dy1, *dy2);
  double s = (dx1dx2 - dy1dy2) / (dx1dx2 + dy1dy2) * 2.0;

  oss << std::setprecision(20) << "[MSG] dx1.dx2 = " << dx1dx2 << " dy1.dy2 = " << dy1dy2 << " diff = " << (dx1dx2-dy1dy2);

  if ( std::abs(s) < 1.0e-14 ) {
    BOOST_TEST_MESSAGE("[MSG] ------------- OK ---------------");
  } else {
    BOOST_TEST_MESSAGE("[MSG] ||||||||||||| KO |||||||||||||||");
  }
  BOOST_TEST_MESSAGE(
      "[MSG] Test observation operator adjoint ");
  BOOST_TEST_MESSAGE(oss.str());

  BOOST_CHECK_SMALL( s, 1.0e-14 );
}

}

#endif
