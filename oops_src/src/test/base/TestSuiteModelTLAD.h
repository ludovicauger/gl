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

#ifndef OOPS_TEST_SUITE_MODEL_TLAD_H_
#define OOPS_TEST_SUITE_MODEL_TLAD_H_

#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>
#include <cmath>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(tl_ad) {
  std::ostringstream oss;
  BOOST_TEST_MESSAGE(
      "[MSG] Test model adjoint ");

  State_ xx(state());
  propagate(xx, true);

  // Call tl
  Increment_ dx1(increment());
  randomize (dx1);

  Increment_ Mdx1(dx1);
  propagate(Mdx1);

  // Call ad
  Increment_ dx2(increment());
  randomize (dx2);
  Increment_ Mtdx2(dx2);
  propagate_ad(Mtdx2);

  // Check result
  double dx1Mtdx2 = dot_product(dx1, Mtdx2);
  double Mdx1dx2 = dot_product(Mdx1, dx2);
  double s = (dx1Mtdx2 - Mdx1dx2) / (dx1Mtdx2 + Mdx1dx2) * 2.0;

  oss << std::setprecision(20) << "[MSG] <dx1,Mtdx2> = " << dx1Mtdx2 << " <Mdx1,dx2> = " << Mdx1dx2 << " diff = " << (dx1Mtdx2-Mdx1dx2);
  BOOST_TEST_MESSAGE(oss.str());

  if ( std::abs(s) < 1.0e-10 ) {
    BOOST_TEST_MESSAGE("[MSG] ------------- OK ---------------");
  } else {
    BOOST_TEST_MESSAGE("[MSG] ||||||||||||| KO |||||||||||||||");
  }
  BOOST_CHECK_SMALL( std::abs(s), 1.0e-10 );
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(model) {
  BOOST_TEST_MESSAGE(
      "[MSG] Test Tangent linear model");

  State_ Mx(state());
  State_ Mx_plus_dx(state());
  Increment_ dx(increment());
  randomize (dx);

  Mx_plus_dx += dx;
  propagate(Mx,true);
  Mx.write(Config_(getConfig(), "Mx"));

  propagate(Mx_plus_dx);
  Mx_plus_dx.write(Config_(getConfig(), "Mx_plus_dx"));

  propagate(dx);
  Mx += dx;
  Mx.write(Config_(getConfig(), "Mx_plus_Mdx"));
}

}

#endif
