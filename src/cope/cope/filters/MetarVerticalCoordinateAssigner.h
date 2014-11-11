/// @file   MetarVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_MetarVerticalCoordinateAssigner_H
#define cope_filters_MetarVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Assigns vertical coordinate of METAR report entries.
/// @ingroup filters

class MetarVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor,ObsValueAccessor,
            VerticalCoordinateAccessor, VerticalCoordinateTypeAccessor,
            PressureCodeAccessor, DatumStatusAccessor, StationAltitudeAccessor,
            DatumRdbFlagAccessor, ReportRdbFlagAccessor, ReportStatusAccessor>
            Entry;
public:
    MetarVerticalCoordinateAssigner(const odb::MetaData& metadata);
    ~MetarVerticalCoordinateAssigner();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    enum Status
    {
        FOUND_STATION_PRESSURE = 0x01,
    };

    void scanEntries(Report& report);
    bool canAssignVerticalCoordinate() const;
    void assignVerticalCoordinate(Report& report);
    void rejectAllEntries(Report& report);

    unsigned int status_;
    Entry entry_;
    Entry stationPressure_;
};

} // namespace cope

#endif // cope_filters_MetarVerticalCoordinateAssigner_H
