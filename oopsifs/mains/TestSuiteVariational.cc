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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE IFS_TEST_VARIATIONAL

#include <iostream>
#include <iomanip>
#include <cmath>
#include "util/Logger.h"

#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>
#include "oops/runs/Run.h"
#include "ifs/IfsTraits.h"
#include "ifs/RunIFS.h"
#include "ifs/instantiateObsErrorFactory.h"
#include "ifs/instantiateTlmFactory.h"
#include "ifs/instantiateIFSMatricesFactory.h"

#include "testsuite/TestSuiteVariationalFixture.h"

namespace ifs {

/*!
 *  TestEnv initializes the test suite for the Ifs model as an OOPS application
 */
class TestEnv: public RunIFS {
public:
  TestEnv() :
      RunIFS(boost::unit_test::framework::master_test_suite().argc,
          boost::unit_test::framework::master_test_suite().argv) {
    TestEnv::fixture_.reset(new test::TestSuiteVariationalFixture<ifs::IfsTraits>() );
    setup(config());
  }

  virtual ~TestEnv() {
    TestEnv::fixture_.reset(0);
  }

  static boost::scoped_ptr<test::TestSuiteVariationalFixture<ifs::IfsTraits> > fixture_;

private:

  // Initialize datas for the whole test suite
  void setup(const eckit::Configuration & fullConfig) {
    int test=0;
    while ((::getenv("OOPS_TEST_DEBUG")!=0) && (test==0)) {
      sleep(1);
    }
    instantiateObsErrorFactory();
    instantiateTlmFactory();
    instantiateIFSMatricesFactory();
    TestEnv::fixture_->setup(fullConfig);
  }

};
}

boost::scoped_ptr<test::TestSuiteVariationalFixture<ifs::IfsTraits> > ifs::TestEnv::fixture_;
namespace test {

  test::TestSuiteVariationalFixture<ifs::IfsTraits> &  getGlobalFixture() {
    return *ifs::TestEnv::fixture_;
  }
}

// -----------------------------------------------------------------------------


typedef ifs::TestEnv TestEnv_;
BOOST_GLOBAL_FIXTURE (TestEnv_);

/*!
 *  Run the generic tests for the Ifs model
 */

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(op_obs_model, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/TestSuiteOpObsTrajModel.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(op_obs_file, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/TestSuiteOpObsTrajFile.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(mix, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/TestSuiteModel.h"
#include "testsuite/TestSuiteChangeResolution.h"
#include "testsuite/TestSuiteMix.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(b, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/TestSuiteB.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(ensemble, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/TestSuiteEnsemble.h"
BOOST_AUTO_TEST_SUITE_END()

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(interpol, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/TestSuiteInterpolator.h"
BOOST_AUTO_TEST_SUITE_END()

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(diagnostic, test::TestSuiteVariationalFixture<ifs::IfsTraits>)
#include "testsuite/DiagnosticEFSO.h"
BOOST_AUTO_TEST_SUITE_END()

// -----------------------------------------------------------------------------
