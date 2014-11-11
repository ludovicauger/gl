/// @file   DateValidator.h
/// @author Tomas Kral, ECMWF, September 2011

#ifndef cope_filters_DateValidator_H
#define cope_filters_DateValidator_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"
#include "cope/core/Report.h"
#include "cope/filters/NullHandler.h"

namespace odb { class MetaData; }

namespace cope {

class Settings;

template <typename FailureHandler = NullHandler>
class DateValidator : public ReportFilter
{
    typedef EntryMaker<DateAccessor> Entry;
public:
    explicit DateValidator(const odb::MetaData& metaData) :
        entry_(metaData),
        allValid_(true),
        failureHandler_(metaData)
    {}

    bool operator()(double* data)
    {
        entry_.wrap(data);
        return validate(entry_);
    }

    bool validate(Entry& entry)
    {
        bool isValidDate = validateDate(entry.date());

        if (!isValidDate)
        {
            allValid_ = false;
            failureHandler_(entry.data());
        }

        return isValidDate;
    }

    Report& operator()(Report& report)
    {
        Report::iterator it(report.begin());
        Report::iterator end(report.end());

        for (; it != end; ++it) operator()(*it);

        return report;
    }

    void loadSettings(const Settings& settings) {}

    operator bool() const { return allValid_; }

    bool isValidDate() { return allValid_; }

protected:
    bool validateDate(int date) const
    {
        bool isMissingDate = (date == odb::MISSING_VALUE_INT);

        if (isMissingDate)
            return false;

        int year = date / 10000;
        int month = date % 10000 / 100;

        bool isValidYear = (year > 1900) && (year < 2100);
        bool isValidMonth = (month >= 1) && (month <= 12);

        if (!isValidYear || !isValidMonth)
            return false;

        int day = date % 100;

        int daysPerMonth[2][12] = {
            {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31},
            {31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31},
        };

        bool isValidDay = (day >= 1) && (day <= daysPerMonth[isLeapYear(year)][month-1]);

        return isValidDay;
    }

    int isLeapYear(int year) const
    {
        return (year > 0) && !(year % 4) && ((year % 100) || !(year % 400)) ? 1 : 0;
    }

private:
    Entry entry_;
    bool allValid_;
    FailureHandler failureHandler_;
};

} // namespace cope

#endif // cope_filters_DateValidator_H
