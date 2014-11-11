/// @file   ReportFilterFactory.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_ReportFilterFactory_H
#define cope_core_ReportFilterFactory_H

#include <map>
#include <string>

namespace odb { class MetaData; }

namespace cope {

class ReportFilter;

class ReportFilterFactory
{
    typedef std::map<std::string, ReportFilterFactory*> Factories;
public:
    static ReportFilter* create(const std::string& name, const odb::MetaData& metaData);

protected:
    ReportFilterFactory(const std::string& name);
    virtual ~ReportFilterFactory();

private:
    virtual ReportFilter* make(const odb::MetaData& metaData) const = 0;

    static Factories* factories;
};

template <typename T>
class ReportFilterMaker : public ReportFilterFactory
{
public:
    ReportFilterMaker(const std::string& name) : ReportFilterFactory(name) {}
private:
    virtual ReportFilter* make(const odb::MetaData& metaData) const { return new T(metaData); }
};

} // namespace cope

#endif // cope_core_ReportFilterFactory_H

