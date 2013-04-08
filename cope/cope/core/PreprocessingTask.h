/// @file PreprocessingTask.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef cope_core_PreprocessingTask_H
#define cope_core_PreprocessingTask_H

#include "cope/core/Task.h"

namespace cope {

/// Preprocesses observation reports.

class PreprocessingTask: public Task
{
public:
    PreprocessingTask(int argc, char* argv[]);
    void run();

private:
    PreprocessingTask(const PreprocessingTask&);
    PreprocessingTask& operator=(const PreprocessingTask&);
};

} // namespace cope

#endif // cope_core_PreprocessingTask_H
