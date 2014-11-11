/// @file   TaskFactory.cc
/// @author Tomas Kral, ECMWF, 2012

#include "cope/core/TaskFactory.h"

namespace cope {

TaskFactory::Factories* TaskFactory::factories = 0;

TaskFactory::TaskFactory(const std::string& name)
{
    if (factories == 0)
        factories = new Factories();

    (*factories)[name] = this;
}

TaskFactory::~TaskFactory()
{
    if (factories != 0)
    {
        delete factories;
        factories = 0;
    }
}

Task* TaskFactory::create(const std::string& name, int argc, char* argv[])
{
    TaskFactory* factory = (*factories)[name];

    if (factory == 0)
        return 0;

    return factory->make(argc, argv);
}

} // namespace cope
