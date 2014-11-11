/// @file Task.cc
/// @copyright ECMWF (c) 2012

#include "cope/core/Task.h"

using namespace std;

namespace cope {

Task::Task(int argc, char* argv[])
  : argc_(argc), argv_(argv)
{}

Task::~Task()
{}

int Task::argc() const { return argc_; }

string Task::argv(int number) const { return argv_[number]; }

} // namespace cope
