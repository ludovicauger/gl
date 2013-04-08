/// @file Task.h
/// @copyright ECMWF (c) 2012

#ifndef cope_core_Task_H
#define cope_core_Task_H

#include <string>

namespace cope {

/// Abstract base class for observation processing tasks.
class Task
{
public:
    virtual ~Task();
    virtual void run() = 0;
    std::string name() const { return name_; }
    void name(const std::string& name) { name_ = name; }
    
protected:
    Task(int argc, char* argv[]);
    int argc() const;
    std::string argv(int number) const;

private:
    std::string name_;
    int argc_;
    char** argv_;
};

} // namespace cope

#endif // cope_core_Task_H
