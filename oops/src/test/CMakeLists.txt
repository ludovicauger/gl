# Does not compile --> CONDITION set to OFF
ecbuild_add_executable( TARGET test_deptype.x
                        SOURCES
                            globalTestFixture.h
                            TestEnvironment.h
                            base/ModelState.h
                            base/IncrementBase.h
                            base/ModelIncrement.h
                            observations/DepType_test.cc
                        CONDITION OFF
                       )
