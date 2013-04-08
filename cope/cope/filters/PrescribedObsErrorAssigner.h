/// @file   PrescribedObsErrorAssigner.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_PrescribedObsErrorAssigner_H
#define cope_filters_PrescribedObsErrorAssigner_H

#include <vector>

#include "cope/utils/Accessors.h"
#include "cope/meteo/ErrorStatistics.h"
#include "cope/core/ReportFilter.h"

namespace odb { class MetaData; }

namespace cope {

class Report;

/*! Computes and assigns prescribed observation error.
 * 
 *  The prescribed observation errors are tabulated for each @c obstype and
 *  @c codetype at standard pressure levels. The error at the actual pressure
 *  level at which the observation was taken is then interpolated using linear
 *  interpolation method.
 */
class PrescribedObsErrorAssigner : public ReportFilter
{
    typedef EntryMaker<VarNoAccessor, ObsTypeAccessor,
            CodeTypeAccessor, VerticalCoordinateAccessor,
            DatumStatusAccessor, VerticalCoordinateTypeAccessor,
            PrescribedErrorAccessor, ObsValueAccessor,
            LatitudeAccessor, LongitudeAccessor> Entry;
public:
    PrescribedObsErrorAssigner(const odb::MetaData& metaData);
    PrescribedObsErrorAssigner(const odb::MetaData& metaData, const ErrorStatistics& errorStatistics);
    ~PrescribedObsErrorAssigner();
    Report& operator()(Report& report);
    void loadSettings(const Settings& settings) {}

private:
    enum Status
    {
        FOUND_GEOPOTENTIAL = (1 << 0),
    };

    void firstPass(Report& report);
    void secondPass(Report& report);

    unsigned int status_;
    Entry entry_;
    Entry geopotential_;
    ErrorStatistics errorStatistics_;
};

} // namespace cope

#endif // cope_filters_PrescribedObsErrorAssigner_H
