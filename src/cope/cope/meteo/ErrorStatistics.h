/// @file   ErrorStatistics.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_meteo_ErrorStatistics_H
#define cope_meteo_ErrorStatistics_H

#include "oda.h"
#include "Log.h"

#include "cope/meteo/constants.h"
#include "cope/utils/Accessors.h"
#include "cope/utils/LookupTable.h"
#include "cope/meteo/IcaoStandardAtmosphere.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/columns/VarNo.h"
#include "cope/columns/GeoArea.h"
#include "cope/utils/FunctionLookupTable.h"

namespace cope {

MAKE_VALUE_ACCESSOR(HuberLeftCutoffAccessor, huberLeftCutoff, "huber_left_cutoff");
MAKE_VALUE_ACCESSOR(HuberRightCutoffAccessor, huberRightCutoff, "huber_right_cutoff");
MAKE_CODE_ACCESSOR(GeoAreaAccessor, geoArea, "geo_area");

/*! This class is used to lookup prescribed observation errors.
   
    @todo Optimize memory usage of this class by allocating only the minimal
    amount of space required to cover all codetypes, varnos and geoareas specified
    in the error statistics file. This can be achieved by doing two passes. In the
    first pass we collect all codetypes, varnos and geoareas and initialize the
    lookup table. In the second pass we fill the table with given vertical error
    profiles.

    @ingroup meteo
*/
class ErrorStatistics
  : public VarNoLookupTable<CodeTypeLookupTable<GeoAreaLookupTable<FunctionLookupTable<> > > >
{
    typedef FunctionLookupTable<> ErrorProfile;
    typedef VarNoLookupTable<CodeTypeLookupTable<GeoAreaLookupTable<FunctionLookupTable<> > > > ErrorLookupTable;
    typedef EntryMaker<CodeTypeAccessor, VarNoAccessor,
            VerticalCoordinateTypeAccessor, VerticalCoordinateAccessor,
            PrescribedErrorAccessor, HuberLeftCutoffAccessor,
            HuberRightCutoffAccessor, GeoAreaAccessor> Entry;
public:
    ErrorStatistics();
    ~ErrorStatistics();

    /// Loads error statistics from file.
    void loadFromFile(const std::string& errorStatisticsFile);

    double lookup(int codeType, int varNo, double latitude, double longitude,
            double verticalCoordinate) const;

    template <typename E>
    double lookup(E& entry) const;

private:
    void fillGeoAreas();
    void assignSurfacePressureErrors();
    int identifyGeoArea(double lat, double lon) const;

    bool useHuber_;
};

template <typename E>
inline double ErrorStatistics::lookup(E& entry) const
{
    double level = odb::MISSING_VALUE_REAL;

    if (entry.verticalCoordinateType() == VerticalCoordinateType::GEOPOTENTIAL_HEIGHT &&
            entry.verticalCoordinate() != odb::MISSING_VALUE_REAL)
    {
        const double& height = entry.verticalCoordinate();
        level = IcaoStandardAtmosphere::pressureAtHeight(height / GRAVITY);
    }
    else if (entry.verticalCoordinateType() == VerticalCoordinateType::PRESSURE)
    {
        level = entry.verticalCoordinate();
    }

    // int geoArea = identifyGeoArea(entry.latitude(), entry.longitude());
    int geoArea = 0;

    return (level != odb::MISSING_VALUE_REAL)
        ? (*this)[entry.varNo()][entry.codeType()][geoArea](log(level))
        : odb::MISSING_VALUE_REAL;
}

} // namespace cope

#endif // cope_meteo_ErrorStatistics_H
