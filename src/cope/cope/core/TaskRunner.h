/// @file TaskRunner.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef cope_core_TaskRunner_H
#define cope_core_TaskRunner_H

#include <Application.h>

namespace cope {

class Task;

class TaskRunner: public Application
{
public:
    TaskRunner(int argc, char* argv[]);
    TaskRunner(cope::Task& task, int argc, char* argv[]);
    ~TaskRunner();

    void task(cope::Task* task);

    /// Runs the task.
    void run();

private:
    cope::Task* task_;
    bool deleteTask_;
};

} // namespace cope

#endif // cope_core_TaskRunner_H
