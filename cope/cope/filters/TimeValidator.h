/// @file   TimeValidator.h
/// @author Tomas Kral, ECMWF, September 2011

#ifndef cope_filters_TimeValidator_H
#define cope_filters_TimeValidator_H

#include "cope/utils/Accessors.h"
#include "cope/filters/NullHandler.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Settings;

template <typename FailureHandler = NullHandler>
class TimeValidator : public ReportFilter
{
    typedef EntryMaker<TimeAccessor> Entry;
public:
    explicit TimeValidator(const odb::MetaData& metaData) :
        entry_(metaData),
        allValid_(true),
        failureHandler_(metaData)
    {}

    bool operator()(double* data)
    {
        entry_.wrap(data);
        return validateEntry(entry_);
    }

    Report& operator()(Report& report)
    {
        Report::iterator it(report.begin());
        Report::iterator end(report.end());

        for (; it != end; ++it) operator()(*it);

        return report;
    }

    void loadSettings(const Settings& settings) {}

    bool validateEntry(Entry& entry)
    {
        const bool isValidTime = validateTime(entry.time());

        if (!isValidTime)
        {
            allValid_ = false;
            failureHandler_(entry.data());
        }

        return isValidTime;
    }

    static bool validateTime(int time)
    {
        if (time == odb::MISSING_VALUE_INT)
            return false;

        int hour = time / 10000;
        int minute = time % 10000 / 100;
        int second = time % 100;

        bool isValidHour = (hour >= 0) && (hour <= 23);
        bool isValidMinute = (minute >= 0) && (minute <= 59);
        bool isValidSecond = (second >= 0) && (second <= 59);

        return isValidHour && isValidMinute && isValidSecond;
    }

    operator bool() const { return allValid_; }

    bool isValidTime() { return allValid_; }

private:
    Entry entry_;
    bool allValid_;
    FailureHandler failureHandler_;
};

} // namespace cope

#endif // cope_filters_TimeValidator_H
