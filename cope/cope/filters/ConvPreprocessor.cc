/// @file   ConvPreprocessor.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/filters/ConvPreprocessor.h"

#include "cope/core/Report.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/columns/ObsType.h"
#include "cope/columns/CodeType.h"

namespace cope {

namespace { ReportFilterMaker<ConvPreprocessor> factory("conv"); }

ConvPreprocessor::ConvPreprocessor(const odb::MetaData& metaData)
  : entry_(metaData),
    airep_(metaData),
    dribu_(metaData),
    ship_(metaData),
    metar_(metaData),
    landSynop_(metaData),
    pilot_(metaData),
    ewp_(metaData),
    awp_(metaData)
{}

Report& ConvPreprocessor::operator()(Report& report)
{
    entry_.wrap(*report.begin());

    switch (entry_.obsType())
    {
        case ObsType::AIREP:
            airep_(report);
            break;

        case ObsType::DRIBU:
            dribu_(report);
            break;

        case ObsType::PILOT:

            switch (entry_.codeType())
            {
                case CodeType::LAND_PILOT:
                case CodeType::SHIP_PILOT:
                    pilot_(report);
                    break;

                case CodeType::EUROPEAN_WIND_PROFILER:
                    ewp_(report);
                    break;

                case CodeType::AMERICAN_WIND_PROFILER:
                    awp_(report);
                    break;
            }

        case ObsType::TEMP:
            // To be implemented.
            // For now the work is delegated to MKCMARPL.
            break;

        case ObsType::SYNOP:

            switch (entry_.codeType())
            {
                case CodeType::SHIP_SYNOP:
                case CodeType::ABBREV_SHIP_SYNOP:
                case CodeType::REDUCED_SHIP_SYNOP:
                case CodeType::AUTOMATIC_SHIP_SYNOP:
                    ship_(report);
                    break;

                case CodeType::METAR:
                    metar_(report);
                    break;

                case CodeType::MANUAL_LAND_SYNOP:
                case CodeType::AUTOMATIC_LAND_SYNOP:
                    landSynop_(report);
                    break;
            }
            break;
    }

    return report;
}

} // namespace cope
