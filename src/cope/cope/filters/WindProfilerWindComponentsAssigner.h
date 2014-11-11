/// @file   WindProfilerWindComponentsAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_WindProfilerWindComponentsAssigner_H
#define cope_filters_WindProfilerWindComponentsAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/meteo/constants.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Assigns zonal and meridional wind components from wind speed and wind
    direction at multiple levels.

    @ingroup filters
*/
class WindProfilerWindComponentsAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor, VerticalCoordinateAccessor,
        VerticalCoordinateTypeAccessor, ObsValueAccessor, LevelAccessor,
        DatumStatusAccessor, DatumRdbFlagAccessor,
        DatumQcFlagAccessor> Entry;
public:
    WindProfilerWindComponentsAssigner(const odb::MetaData& metaData);

    ~WindProfilerWindComponentsAssigner();

    Report& operator()(Report& report);

    void loadSettings(const Settings& settings) {}

private:
    enum Status
    {
        FOUND_SPEED = 0x01,
        FOUND_DIRECTION = 0x02,
        FOUND_ZONAL = 0x04,
        FOUND_MERIDIONAL = 0x08,
        FOUND_ALL = (FOUND_SPEED | FOUND_DIRECTION | FOUND_ZONAL |
                     FOUND_MERIDIONAL),
    };

    static void checkConsistency(const Entry& speed, const Entry& direction);

    static void assignValues(const Entry& speed, const Entry& direction,
            Entry& zonal, Entry& meridional);

    static void assignFlags(Entry& speed, Entry& direction, Entry& zonal,
        Entry& meridional);

    static double computeZonal(double speed, double direction)
    {
        bool speedIsNotMissing = (speed != odb::MISSING_VALUE_REAL);
        bool directionIsNotMissing = (direction != odb::MISSING_VALUE_REAL);

        return (speedIsNotMissing && directionIsNotMissing)
            ? - speed * sin(direction * DEGREES_TO_RADIANS)
            : odb::MISSING_VALUE_REAL;
    }

    static double computeMeridional(double speed, double direction)
    {
        bool speedIsNotMissing = (speed != odb::MISSING_VALUE_REAL);
        bool directionIsNotMissing = (direction != odb::MISSING_VALUE_REAL);

        return (speedIsNotMissing && directionIsNotMissing)
            ? - speed * cos(direction * DEGREES_TO_RADIANS)
            : odb::MISSING_VALUE_REAL;
    }

    Entry entry_;
    Entry speed_;
    Entry direction_;
    Entry zonal_;
    Entry meridional_;
};

} // namespace cope

#endif // cope_filters_WindProfilerWindComponentsAssigner_H
