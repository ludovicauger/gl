/// @file   DateTimeValidator.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/DateTimeValidator.h"

#include "Log.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ReportStatus.h"

namespace {

int isLeapYear(int year)
{
    return (year > 0) && !(year % 4) && ((year % 100) || !(year % 400)) ? 1 : 0;
}

bool isValidDate(int date)
{
    int daysPerMonth[2][12] = {
        {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31},
        {31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31},
    };

    int year = date / 10000;
    int month = date % 10000 / 100;
    int day = date % 100;

    bool isValidYear = (year > 1900) && (year < 2100);
    bool isValidMonth = (month >= 1) && (month <= 12);

    if (isValidYear && isValidMonth)
    {
        return (day >= 1) && (day <= daysPerMonth[isLeapYear(year)][month-1]);
    }

    return false;
}

bool isValidTime(int time)
{
    int hour = time / 10000;
    int minute = time % 10000 / 100;
    int second = time % 100;

    bool isValidHour = (hour >= 0) && (hour <= 23);
    bool isValidMinute = (minute >= 0) && (minute <= 59);
    bool isValidSecond = (second >= 0) && (second <= 59);

    return isValidHour && isValidMinute && isValidSecond;
}

} // namespace (anonymous)

namespace cope {

namespace { ReportFilterMaker<DateTimeValidator> factory("DateTimeValidator"); }

DateTimeValidator::DateTimeValidator(const odb::MetaData& metaData)
  : entry_(metaData)
{}

Report& DateTimeValidator::operator()(Report& report)
{
    Report::iterator it(report.begin());
    Report::iterator end(report.end());

    for (; it != end; ++it)
    {
        entry_.wrap(*it);

        if (!isValidDate(entry_.date()))
        {
            Log::warning()
                << "DateTimeValidator: Found invalid date ("
                << entry_.date() << ")." << endl;
            entry_.reportStatus() |= ReportStatus::REJECTED;
        }

        if (!isValidTime(entry_.time()))
        {
            Log::warning()
                << "DateTimeValidator: Found invalid time ("
                << entry_.date() << ")." << endl;
            entry_.reportStatus() |= ReportStatus::REJECTED;
        }
    }

    return report;
}

} // namespace cope
