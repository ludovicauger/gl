/// @file TaskRunner.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/core/TaskRunner.h"

#include <iostream>
#include <Log.h>

#include "cope/core/Task.h"
#include "cope/core/TaskFactory.h"

using namespace std;

namespace cope {

TaskRunner::TaskRunner(int argc, char* argv[])
  : Application(argc, argv),
    task_(TaskFactory::create(argv[1], argc - 1, argv + 1)),
    deleteTask_(true)
{}

TaskRunner::TaskRunner(cope::Task& task, int argc, char* argv[])
  : Application(argc, argv),
    task_(&task),
    deleteTask_(false)
{}

TaskRunner::~TaskRunner()
{
    if (deleteTask_)
    {
        delete task_;
    }
}

void TaskRunner::task(cope::Task* task)
{
    task_ = task;
}

void TaskRunner::run()
{
    if (task_ == 0)
    {
        cerr << appName() << ": Unknown command: " << endl;
        return;
    }

    task_->run();

    if (deleteTask_)
    {
        delete task_;
        task_ = 0;
    }
}

} // namespace cope
