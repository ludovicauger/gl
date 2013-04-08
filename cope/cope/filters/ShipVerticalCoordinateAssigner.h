/// @file   ShipVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_ShipVerticalCoordinateAssigner_H
#define cope_filters_ShipVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Assigns vertical coordinate of SHIP reports.
/// @ingroup filters

class ShipVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor,ObsValueAccessor,
            VerticalCoordinateAccessor, VerticalCoordinateTypeAccessor,
            PressureCodeAccessor, DatumStatusAccessor, DatumEvent1Accessor,
            DatumRdbFlagAccessor> Entry;
public:
    ShipVerticalCoordinateAssigner(const odb::MetaData& metaData);
    ~ShipVerticalCoordinateAssigner();
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    enum Status
    {
        FOUND_MSL_PRESSURE = 0x01,
        FOUND_STATION_PRESSURE = 0x02,
    };

    void firstPass(Report& report);
    void scanEntries(Entry& entry);
    void secondPass(Report& report);
    void assignVerticalCoordinate(Entry& entry);

    bool status_;
    Entry entry_;
    Entry seaLevelPressure_;
    Entry stationPressure_;
};

} // namespace cope

#endif // cope_filters_ShipVerticalCoordinateAssigner_H
