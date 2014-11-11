/// @file   RelativeHumidityAssigner.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/RelativeHumidityAssigner.h"

#include "Log.h"

#include "cope/meteo/constants.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/DatumRdbFlag.h"
#include "cope/meteo/RelativeHumidity.h"
#include "cope/meteo/RelativeHumidityError.h"
#include "cope/utils/MissingValueHandler.h"

namespace {

double computeRelativeHumidity(double temperature, double dewPoint)
{
    using namespace cope;
    return handleMissingValue(RelativeHumidity<Buck1981>())(temperature, dewPoint);
}

double computeRelativeHumidityError(double temperature)
{
    using namespace cope;
    return handleMissingValue(RelativeHumidityError())(temperature);
}

} // namespace (anonymous)

namespace cope {

namespace { ReportFilterMaker<RelativeHumidityAssigner> factory("RelativeHumidityAssigner"); }

RelativeHumidityAssigner::RelativeHumidityAssigner(const odb::MetaData& metaData) :
    status_(0),
    entry_(metaData),
    temperature_(metaData),
    dewPoint_(metaData),
    relativeHumidity_(metaData)
{}

RelativeHumidityAssigner::~RelativeHumidityAssigner()
{}

Report& RelativeHumidityAssigner::operator()(Report& report)
{
    scanReportEntries(report);

    if ((status_ & FOUND_ALL) == FOUND_ALL)
    {
        assignRelativeHumidity();
        assignRelativeHumidityError();
    }
    return report;
}

void RelativeHumidityAssigner::scanReportEntries(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        switch (entry_.varNo())
        {
            case VarNo::TEMPERATURE_AT_2M:
            case VarNo::TEMPERATURE_IN_UPPER_AIR:
                if (bool(status_ & FOUND_TEMPERATURE))
                    Log::warning()
                        << "RelativeHumidityAssigner: "
                        << "Air temperature entry found more than once."
                        << endl;
                temperature_ = entry_;
                status_ |= FOUND_TEMPERATURE;
                break;
        
            case VarNo::DEW_POINT_AT_2M:
            case VarNo::DEW_POINT_IN_UPPER_AIR:
                if (bool(status_ & FOUND_DEW_POINT))
                    Log::warning()
                        << "RelativeHumidityAssigner: "
                        << "Dew point entry found more than once."
                        << endl;
                dewPoint_ = entry_;
                status_ |= FOUND_DEW_POINT;
                break;
        
            case VarNo::RELATIVE_HUMIDITY_AT_2M:
            case VarNo::RELATIVE_HUMIDITY_IN_UPPER_AIR:
                if (bool(status_ & FOUND_RELATIVE_HUMIDITY))
                    Log::warning()
                        << "RelativeHumidityAssigner: "
                        << "Relative humidity entry found more than once."
                        << endl;
                relativeHumidity_ = entry_;
                status_ |= FOUND_RELATIVE_HUMIDITY;
                break;
        }
    }
}

void RelativeHumidityAssigner::assignRelativeHumidity()
{
    unsigned int flag = max(
            DatumRdbFlag::VARIABLE_MASK & temperature_.datumRdbFlag(),
            DatumRdbFlag::VARIABLE_MASK & dewPoint_.datumRdbFlag());

    relativeHumidity_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
    if (temperature_.obsValue() != odb::MISSING_VALUE_REAL && dewPoint_.obsValue() != odb::MISSING_VALUE_REAL)
        relativeHumidity_.datumRdbFlag() |= flag;

    if (flag >= FLAG_LIMIT)
    {
        relativeHumidity_.obsValue() = odb::MISSING_VALUE_REAL;
        return;
    }

    relativeHumidity_.obsValue() = computeRelativeHumidity(
            temperature_.obsValue(), dewPoint_.obsValue());
}

void RelativeHumidityAssigner::assignRelativeHumidityError()
{
    relativeHumidity_.prescribedError() = (relativeHumidity_.obsValue() != odb::MISSING_VALUE_REAL)
        ? computeRelativeHumidityError(temperature_.obsValue())
        : odb::MISSING_VALUE_REAL;
}

} // namespace cope
