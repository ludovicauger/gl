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

#ifndef OOPS_TEST_SUITE_MIX_H_
#define OOPS_TEST_SUITE_MIX_H_

#include <iostream>
#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(change_of_variable_adjoint) {
  BOOST_TEST_MESSAGE(
      "Change of variable adjoint test ");

  boost::scoped_ptr<GenericMatrix_> change_of_variable(
      MatrixFactory_::create(Config_(getConfig(), "change_of_variable")));

  Increment_ xx(increment());
  B().randomize(xx);
  Increment_ yy(increment());
  B().randomize(yy);
  change_of_variable->multiply(yy);

  Increment_ Fx(xx);
  change_of_variable->inverseMultiply(Fx);
  Increment_ Fty(yy);
  change_of_variable->transposeInverseMultiply(Fty);

  double p1 = dot_product(xx, Fty);
  double p2 = dot_product(yy, Fx);
  double s = std::abs((p1 - p2) / (p1 + p2) * 2.0);
  double digits = -log10(s);

  xx -= Fx;
  double zz = dot_product(xx, xx);
  std::ostringstream oss1;
  oss1 << "ADJOINT TEST: ||x-F(x)|| = " << std::setprecision(20) << zz;
  BOOST_TEST_MESSAGE(oss1.str());
  BOOST_REQUIRE( zz > 1.0 );

  std::ostringstream oss2;
  oss2 << "ADJOINT TEST: x.Ft(y)= "
  << std::setprecision(20) << ((double) p1) << " y.F(x)= "
  << std::setprecision(20) << ((double) p2) << " digits = " << digits;
  BOOST_TEST_MESSAGE(oss2.str());
  checkDigits (digits);
  }

// -----------------------------------------------------------------------------
  BOOST_AUTO_TEST_CASE(vertical_profile) {
    BOOST_TEST_MESSAGE(
        "Vertical profile multiplier test ");

    boost::scoped_ptr<GenericMatrix_> forward(
        MatrixFactory_::create(
            Config_(getConfig(), "vertical_profile_forward")));
    boost::scoped_ptr<GenericMatrix_> backward(
        MatrixFactory_::create(
            Config_(getConfig(), "vertical_profile_backward")));

    Increment_ dx(increment());
    B().randomize(dx);
    Increment_ dy(dx);
    forward->multiply(dy);
    backward->multiply(dy);

    dx -= dy;
    double zz = dot_product(dx, dx);
    std::ostringstream oss1;
    oss1 << "Vertical profile multiplier: ||x-F(Finv((x))|| = " << std::setprecision(20) << zz;
    BOOST_TEST_MESSAGE(oss1.str());
    BOOST_CHECK_SMALL( zz, 0.000001 );
  }

// -----------------------------------------------------------------------------
  BOOST_AUTO_TEST_CASE(tapering) {
    BOOST_TEST_MESSAGE(
        "Tapering test");

    boost::scoped_ptr<GenericMatrix_> tapering(
        MatrixFactory_::create(Config_(getConfig(), "tapering")));
    boost::scoped_ptr<GenericMatrix_> tapering_sqrt(
        MatrixFactory_::create(Config_(getConfig(), "tapering_sqrt")));

    Increment_ dx(increment());
    B().randomize(dx);
    Increment_ dy(dx);
    tapering->multiply(dy);

    Increment_ dz(dx);
    tapering_sqrt->multiply(dz);
    tapering_sqrt->multiply(dz);

    dx -= dy;
    double zz = dot_product(dx, dx);
    std::ostringstream oss1;
    oss1 << "Tapering test: ||x-F(x)|| = " << std::setprecision(20) << zz;
    BOOST_TEST_MESSAGE(oss1.str());
    BOOST_REQUIRE( zz > 1.0 );

    dy -= dz;
    zz = dot_product(dy, dy);
    std::ostringstream oss2;
    oss2 << "Tapering test: ||Fx-sqrtF(sqrtF(x))|| = " << std::setprecision(20) << zz;
    BOOST_TEST_MESSAGE(oss2.str());
    BOOST_CHECK_SMALL( zz, 0.000001 );

  }

  // -----------------------------------------------------------------------------
  BOOST_AUTO_TEST_CASE(norm_matrix) {
    BOOST_TEST_MESSAGE(
        "Norm Matrix test ");

    boost::scoped_ptr<GenericMatrix_> norm_matrix(
        MatrixFactory_::create(Config_(getConfig(), "norm_matrix")));

    State_ xx(state());
    State_ Fx(xx);
    norm_matrix->multiply(Fx);

    Increment_ dx(increment());
    dx.diff(Fx,xx);
    double zz = dot_product(dx, dx);
    std::ostringstream oss1;
    oss1 << "NORM MATRIX TEST: ||x-F(x)|| = " << std::setprecision(20) << zz;
    BOOST_TEST_MESSAGE(oss1.str());
    BOOST_CHECK( zz > 1.0 );
  }

  // -----------------------------------------------------------------------------
  BOOST_AUTO_TEST_CASE(fields_leak_mem) {
    BOOST_TEST_MESSAGE(
        "Fields leak memory test ");

    int nalloc = getConfig().getInt("number_of_allocations");
    for (int iter=0; iter < nalloc; iter++) {
      State_ xx(state());
    }
  }

  // -----------------------------------------------------------------------------
  BOOST_AUTO_TEST_CASE(fields_base_leak_mem) {
    BOOST_TEST_MESSAGE(
        "Fields base leak memory test ");

    int nalloc = getConfig().getInt("number_of_allocations");
    for (int iter=0; iter < nalloc; iter++) {
      Increment_ dx(increment());
    }
  }

}

#endif
