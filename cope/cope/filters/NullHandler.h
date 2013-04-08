/// @file   NullHandler.h
/// @author Tomas Kral, ECMWF, September 2011

#ifndef cope_filters_NullHandler_H
#define cope_filters_NullHandler_H

namespace odb { class MetaData; }

namespace cope {

class Report;
class Settings;

class NullHandler : public ReportFilter
{
public:
    explicit NullHandler(const odb::MetaData& metaData) {}
    void operator()(double* data) {}
    Report& operator()(Report& report) { return report; }
    void loadSettings(const Settings& settings) {}
};

} // namespace cope

#endif // cope_filters_NullHandler_H
