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

#ifndef TEST_BASE_INCREMENTBASE_H_
#define TEST_BASE_INCREMENTBASE_H_

#include <iostream>
#include <string>
#include <cmath>

#include <boost/test/unit_test.hpp>
#include <boost/test/floating_point_comparison.hpp>

#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/base/ModelState.h"
#include "test/TestEnvironment.h"
#include "util/dot_product.h"
#include "util/Config.h"

namespace test {

// A singleton - so we don't re-make States for every test

template <typename MODEL> class TestIncrementMaker {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;

 public:
  static TestIncrementMaker<MODEL>& getInstance() {
    static TestIncrementMaker<MODEL> theTestIncrementMaker;
    return theTestIncrementMaker;
  }

  const Increment_ * increment() const {return dx_;}
  const oops::ModelSpaceCovarianceBase<MODEL> * covariance() const {return B_;}
 private:
  TestIncrementMaker<MODEL>() {
    const util::Config * config_ = TestEnvironment<MODEL>::getInstance().config();

// Setup a state
    const util::Config resolConfig(*config_, "resolution");
    const Geometry_ resol(resolConfig);
    const util::Config modelConfig(*config_, "model");
    const typename MODEL::ModelConfiguration model(resol, modelConfig);
    const util::Config bgConfig(*config_, "state");
    oops::ModelState<MODEL> * xx = new oops::ModelState<MODEL>(model, bgConfig);

//  Setup B matrix
    const util::Config covar(*config_, "Covariance");
    B_ = oops::CovarianceFactory<MODEL>::create(covar, resol);
    B_->linearize(*xx, resol);
    dx_ = B_->newIncrement();
  }

  ~TestIncrementMaker<MODEL>() {
    delete dx_;
    delete B_;
  }

  TestIncrementMaker<MODEL>(TestIncrementMaker<MODEL> const &);
  void operator=(TestIncrementMaker<MODEL> const &);

  Increment_ * dx_;
  oops::ModelSpaceCovarianceBase<MODEL> * B_;
};

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementConstructFromB() {
  typedef typename MODEL::Increment             Increment_;

  const oops::ModelSpaceCovarianceBase<MODEL> *
    B = TestIncrementMaker<MODEL>::getInstance().covariance();
  const Increment_ * dx = B->newIncrement();
  BOOST_CHECK(dot_product(*dx, *dx) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementCopyConstructor() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// Copy the Increment_ - copyFields=true
  Increment_ cc(bb);
  BOOST_CHECK(dot_product(cc, cc) > 0.0);

// Check that the copy is equal to the original
  cc -= bb;
  BOOST_CHECK(dot_product(cc, cc) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementTriangle() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);
  Increment_ cc(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(cc);

// test triangle inequality
  double dotbb = dot_product(bb, bb);
  BOOST_CHECK(dotbb > 0.0);

  double dotcc = dot_product(cc, cc);
  BOOST_CHECK(dotcc > 0.0);

  Increment_ dd(bb);
  dd += cc;
  double dotdd =  dot_product(dd, dd);
  BOOST_CHECK(std::sqrt(dotdd) < std::sqrt(dotbb) + std::sqrt(dotcc));
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementOpMinusEq() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test = and -=
  Increment_ cc(bb);
  cc = bb;
  cc -= bb;
  BOOST_CHECK(dot_product(cc, cc) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementOpPlusEq() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test *= and +=
  Increment_ cc(bb);
  cc *= 2.0;
  Increment_ dd(bb);
  dd += bb;

  cc -= dd;
  BOOST_CHECK_SMALL(dot_product(cc, cc), 1e-6);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementDotProduct() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test symmetry of dot product
  Increment_ cc(bb);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(cc);
  BOOST_CHECK_CLOSE(dot_product(bb, cc), dot_product(cc, bb), 1e-4);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementZero() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test zero
  bb.zero();
  BOOST_CHECK(dot_product(bb, bb) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testIncrementAxpy() {
  typedef typename MODEL::Increment             Increment_;

  const Increment_ * aa = TestIncrementMaker<MODEL>::getInstance().increment();
  Increment_ bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);
  Increment_ cc(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(cc);

// test axpy
  Increment_ dd(cc);
  dd.axpy(2.0, bb);

  Increment_ ee(cc);
  ee += bb;
  ee += bb;

  ee -= dd;
  BOOST_CHECK_SMALL(dot_product(ee, ee), 1e-6);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void initTestSuiteIncrement() {
  boost::unit_test::test_suite * ts = BOOST_TEST_SUITE("test_increment");

  ts->add(BOOST_TEST_CASE(&testIncrementConstructFromB<MODEL>));
  ts->add(BOOST_TEST_CASE(&testIncrementCopyConstructor<MODEL>));
  ts->add(BOOST_TEST_CASE(&testIncrementTriangle<MODEL>));
  ts->add(BOOST_TEST_CASE(&testIncrementOpMinusEq<MODEL>));
  ts->add(BOOST_TEST_CASE(&testIncrementOpPlusEq<MODEL>));
  ts->add(BOOST_TEST_CASE(&testIncrementDotProduct<MODEL>));
  ts->add(BOOST_TEST_CASE(&testIncrementAxpy<MODEL>));

  boost::unit_test::framework::master_test_suite().add(ts);
}

// -----------------------------------------------------------------------------

}  // namespace test

#endif  // TEST_BASE_INCREMENTBASE_H_
