/// @file   DateTimeValidator.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_DateTimeValidator_H
#define cope_filters_DateTimeValidator_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

/// Validates date and time values.
/// @ingroup filters

class DateTimeValidator : public ReportFilter
{
    typedef EntryMaker<DateAccessor, TimeAccessor, ReportStatusAccessor> Entry;
public:
    explicit DateTimeValidator(const odb::MetaData& metaData);
    Report& operator()(Report& report);

private:
    Entry entry_;
};

} // namespace cope

#endif // cope_filters_DateTimeValidator_H
