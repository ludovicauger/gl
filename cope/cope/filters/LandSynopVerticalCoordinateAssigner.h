/// @file   LandSynopVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_LandSynopVerticalCoordinateAssigner_H
#define cope_filters_LandSynopVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report; 

/// Assigns vertical coordinate of LAND-SYNOP report entries.
/// @ingroup filters

class LandSynopVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<SequenceNoAccessor, VarNoAccessor,
        ObsValueAccessor, VerticalCoordinateTypeAccessor,
        VerticalCoordinateAccessor, StationAltitudeAccessor,
        PressureCodeAccessor, DatumStatusAccessor,
        ReportStatusAccessor, ReportRdbFlagAccessor,
        DatumEvent1Accessor, DatumRdbFlagAccessor> Entry;
public:
    LandSynopVerticalCoordinateAssigner(const odb::MetaData& metaData);
    ~LandSynopVerticalCoordinateAssigner();

    Report& operator()(Report& report);

    void loadSettings(const Settings& settings) {}

private:
    enum Status
    {
        FOUND_STATION_PRESSURE = 0x01,
        FOUND_MSL_PRESSURE = 0x02,
        FOUND_REPORTED_PRESSURE = 0x04,
        FOUND_GEOPOTENTIAL = 0x08,
        FOUND_ANY_PRESSURE = (FOUND_STATION_PRESSURE | FOUND_MSL_PRESSURE |
                              FOUND_REPORTED_PRESSURE)
    };

    void firstPass(Report& report);
    void scanEntries(Entry& entry);
    void chooseSurfacePressure();
    void assignVerticalCoordinate(Report& report);
    void assignDatumStatusAndDatumEvent1();
    void rejectAllEntries(Report& report);

    void updateStatus(unsigned int flag) { status_ |= flag; }
    bool hasFound(unsigned int flag) { return (status_ & flag) == flag; }

    void msl(Entry& entry) { msl_ = entry; }
    void station(Entry& entry) { station_ = entry; }
    void reported(Entry& entry) { reported_ = entry; }
    void surfacepressure(Entry& entry) { surfacePressure_ = entry; }

    unsigned int status_;
    Entry entry_;
    Entry msl_;
    Entry station_;
    Entry reported_;
    Entry surfacePressure_;
    Entry geopotential_;
};

} // namespace cope

#endif // cope_filters_LandSynopVerticalCoordinateAssigner_H
