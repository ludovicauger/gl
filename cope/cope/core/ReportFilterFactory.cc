/// @file   ReportFilterFactory.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/core/ReportFilterFactory.h"

namespace cope {

ReportFilterFactory::Factories* ReportFilterFactory::factories = 0;

ReportFilterFactory::ReportFilterFactory(const std::string& name)
{
    if (factories == 0)
        factories = new Factories();

    (*factories)[name] = this;
}

ReportFilterFactory::~ReportFilterFactory()
{
    if (factories != 0)
    {
        delete factories;
        factories = 0;
    }
}

ReportFilter* ReportFilterFactory::create(const std::string& name, const odb::MetaData& metaData)
{
    ReportFilterFactory* factory = (*factories)[name];

    if (factory == 0)
        return 0;

    return factory->make(metaData);
}

} // namespace cope
