/// @file   TaskFactory.h
/// @author Tomas Kral, ECMWF, 2012

#ifndef cope_core_TaskFactory_H
#define cope_core_TaskFactory_H

#include <map>
#include <string>

namespace cope {

class Task;

class TaskFactory
{
    typedef std::map<std::string, TaskFactory*> Factories;
public:
    static Task* create(const std::string& name, int argc, char* argv[]);

protected:
    TaskFactory(const std::string& name);
    virtual ~TaskFactory();

private:
    virtual Task* make(int argc, char* argv[]) const = 0;
    static Factories* factories;
};

template <typename T>
class TaskFactoryMaker: public TaskFactory
{
public:
    TaskFactoryMaker(const std::string& name) : TaskFactory(name) {}
private:
    virtual Task* make(int argc, char* argv[]) const { return new T(argc, argv); }
};

} // namespace cope

#endif // cope_core_TaskFactory_H
