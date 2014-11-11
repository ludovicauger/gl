/// @file   PrecipitationSplitter.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/PrecipitationSplitter.h"

#include "cope/meteo/constants.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/DatumRdbFlag.h"

namespace cope {

namespace {
    ReportFilterMaker<PrecipitationSplitter> factory("PrecipitationSplitter");
}

PrecipitationSplitter::PrecipitationSplitter(const odb::MetaData& metaData)
  : entry_(metaData),
    duration_(metaData),
    rainfall_(metaData),
    snowfall_(metaData),
    temperature_(metaData),
    status_(0)
{}

PrecipitationSplitter::~PrecipitationSplitter()
{}

Report& PrecipitationSplitter::operator()(Report& report)
{
    scanReportEntries(report);

    if ((status_ & FOUND_ALL_INPUTS) == FOUND_ALL_INPUTS)
    {
        assignRainfallAndSnowfall();
    }

    return report;
}

void PrecipitationSplitter::scanReportEntries(Report& report)
{
    status_ = 0;

    for (Report::iterator it = report.begin(); it != report.end(); ++it)
    {
        entry_.wrap(*it);

        switch (entry_.varNo())
        {
        case VarNo::RAIN_DURATION:
            duration_ = entry_;
            status_ |= FOUND_DURATION;
            break;

        case VarNo::RAINFALL_IN_6H:
            rainfall_ = entry_;
            status_ |= FOUND_RAINFALL;
            break;

        case VarNo::SNOWFALL_IN_6H:
            snowfall_ = entry_;
            status_ |= FOUND_SNOWFALL;
            break;

        case VarNo::TEMPERATURE_AT_2M:
            temperature_ = entry_;
            status_ |= FOUND_TEMPERATURE;
            break;
        }
    }
}

int PrecipitationSplitter::determinePrecipitationType(double precipitation,
        double temperatureAt2m)
{
    const double SNOWFALL_BOUND = TRIPLE_POINT_TEMPERATURE - 2.0;
    const double RAINFALL_BOUND = TRIPLE_POINT_TEMPERATURE + 2.0;

    bool precipitationIsMissing = (precipitation == odb::MISSING_VALUE_REAL);
    bool temperatureAt2mIsMissing = (temperatureAt2m == odb::MISSING_VALUE_REAL);

    if (precipitationIsMissing || temperatureAt2mIsMissing)
        return UNKNOWN;

    if (temperatureAt2m <= SNOWFALL_BOUND) return SNOWFALL;
    else if (temperatureAt2m >= RAINFALL_BOUND) return RAINFALL;
    else return MIXED;
};

void PrecipitationSplitter::assignRainfallAndSnowfall()
{
    const double precipitation = compute6hrPrecipitation();
    const double t2m = temperature_.obsValue();

    const unsigned int datumRdbFlag = max(max(
        rainfall_.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK,
        duration_.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK),
        temperature_.datumRdbFlag() & DatumRdbFlag::VARIABLE_MASK);

    switch (determinePrecipitationType(precipitation, t2m))
    {
        case SNOWFALL:
        rainfall_.obsValue() = odb::MISSING_VALUE_REAL;
        rainfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;

        if (status_ & FOUND_SNOWFALL)
        {
            snowfall_.obsValue() = precipitation;
            snowfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
            snowfall_.datumRdbFlag() |= datumRdbFlag;
        }
        break;

        case RAINFALL:
        rainfall_.obsValue() = precipitation;
        rainfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
        rainfall_.datumRdbFlag() |= datumRdbFlag;

        if (status_ & FOUND_SNOWFALL)
        {
            snowfall_.obsValue() = odb::MISSING_VALUE_REAL;
            snowfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
        }
        break;

        case MIXED:
        {
        double factor = 1.0 - ((t2m - (TRIPLE_POINT_TEMPERATURE - 2.0)) / 4.0);
        double snowfall = precipitation * factor;
        rainfall_.obsValue() = max(precipitation - snowfall, 0.0);
        rainfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
        rainfall_.datumRdbFlag() |= datumRdbFlag;

        if (status_ & FOUND_SNOWFALL)
        {
            snowfall_.obsValue() = snowfall;
            snowfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
            snowfall_.datumRdbFlag() |= datumRdbFlag;
        }
        } break;

        case UNKNOWN:
        rainfall_.obsValue() = odb::MISSING_VALUE_REAL;
        rainfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;

        if (status_ & FOUND_SNOWFALL)
        {
            snowfall_.obsValue() = odb::MISSING_VALUE_REAL;
            snowfall_.datumRdbFlag() &= DatumRdbFlag::VERTICAL_COORDINATE_MASK;
        }
        break;

        default:
            ASSERT(!"Invalid precipitation type!");
    }
}

double PrecipitationSplitter::compute6hrPrecipitation() const
{
    const double amount = rainfall_.obsValue();
    const double duration = duration_.obsValue();

    return (amount != odb::MISSING_VALUE_REAL) && (duration != odb::MISSING_VALUE_REAL)
        ? amount * 6.0 / duration
        : odb::MISSING_VALUE_REAL;
}

} // namespace cope
