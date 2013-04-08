/// @file   DribuVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_DribuVerticalCoordinateAssigner_H
#define cope_filters_DribuVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/Report.h"
#include "cope/core/ReportFilter.h"

namespace cope {

/// Assigns vertical coordinate of DRIBU report entries.
///
/// If the vertical coordinate is geopotential at 0gpm, the report is scanned
/// for surface pressure observation and uses that value to set the vertical
/// coordinate of other entries in the report.
///
/// If the vertical coordinate value is missing or the vertical coordinate
/// type is not recognized, the observation report is rejected.
///
/// @ingroup filters

class DribuVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor,ObsValueAccessor,
            VerticalCoordinateAccessor, VerticalCoordinateTypeAccessor,
            PressureCodeAccessor, DatumStatusAccessor, DatumEvent1Accessor,
            DatumRdbFlagAccessor> Entry;

public:
    DribuVerticalCoordinateAssigner(const odb::MetaData& metaData);

    ~DribuVerticalCoordinateAssigner();

    Report& operator()(Report& report);

    void loadSettings(const Settings& settings) {}

private:
    enum Status
    {
        FOUND_MSL_PRESSURE = 0x01,
        FOUND_STATION_PRESSURE = 0x02,
    };


    void firstPass(Report& report);
    void scanEntries(Entry& entry);
    void selectSurfacePressureEntry();
    void secondPass(Report& report);
    void assignVerticalCoordinate(Entry& entry);

    Entry entry_;
    bool status_;
    Entry mslPressure_;
    Entry stationPressure_;
    Entry surfacePressure_;
};

} // namespace cope

#endif // cope_filters_DribuVerticalCoordinateAssigner_H

