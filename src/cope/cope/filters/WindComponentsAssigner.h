/// @file   WindComponentsAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_WindComponentsAssigner_H
#define cope_filters_WindComponentsAssigner_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"

namespace cope {

class Report;

/*! Computes and assigns zonal and meridional wind components.
 *
 *  If either wind speed or wind direction is missing, components
 *  are not computed and the datum status flag is set to rejected.
 *  If the vertical coordinates at which the wind speed and the wind direction were
 *  observed are not consistent, the wind components are set to
 *  missing value and datum status flag is set rejected.
 *
 *  @ingroup filters
 */
class WindComponentsAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor,VerticalCoordinateAccessor,
        VerticalCoordinateTypeAccessor, ObsValueAccessor,
        DatumStatusAccessor, DatumRdbFlagAccessor> Entry;

    enum Status
    {
        FOUND_SPEED = 0x01,
        FOUND_DIRECTION = 0x02,
        FOUND_ZONAL = 0x04,
        FOUND_MERIDIONAL = 0x08,
        FOUND_ALL = (FOUND_SPEED | FOUND_DIRECTION | FOUND_ZONAL |
                     FOUND_MERIDIONAL),
    };

public:
    explicit WindComponentsAssigner(const odb::MetaData& metaData);
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    bool findEntries(Report& report);
    void assignValues();
    void assignFlags();

    static double computeZonal(double speed, double direction);
    static double computeMeridional(double speed, double direction);

private:
    unsigned int status_;
    Entry entry_;
    Entry speed_;
    Entry direction_;
    Entry zonal_;
    Entry meridional_;
};

} // namespace cope

#endif // cope_filters_WindComponentsAssigner_H
