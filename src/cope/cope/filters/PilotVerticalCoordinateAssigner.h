/// @file   PilotVerticalCoordinateAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_PilotVerticalCoordinateAssigner_H
#define cope_filters_PilotVerticalCoordinateAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/// Assigns vertical coordinate of PILOT reports.
///
/// @warning This filter expects that geopotential is the first entry of each
/// level. The reason is that there is no column that would explicitly signify
/// a level number.
///
/// @ingroup filters

class PilotVerticalCoordinateAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor, ObsValueAccessor, StationAltitudeAccessor,
            VerticalCoordinateAccessor, VerticalCoordinateTypeAccessor,
            DatumStatusAccessor, ReportEvent1Accessor> Entry;
public:
    PilotVerticalCoordinateAssigner(const odb::MetaData& metaData);
    ~PilotVerticalCoordinateAssigner();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    Entry entry_;
    Entry geopotential_;
};

} // namespace cope

#endif // cope_filters_PilotVerticalCoordinateAssigner_H
