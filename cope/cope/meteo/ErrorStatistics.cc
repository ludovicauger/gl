/// @file   ErrorStatistics.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/meteo/ErrorStatistics.h"

#include "oda.h"

#include "cope/columns/VarNo.h"
#include "cope/columns/CodeType.h"
#include "cope/columns/GeoArea.h"
#include "cope/columns/VerticalCoordinateType.h"
#include "cope/table/VarNoTable.h"
#include "cope/table/CodeTypeTable.h"
#include "cope/table/GeoAreaTable.h"
#include "cope/utils/GeoArea.h"

using namespace std;

namespace cope {

namespace {

double computeReductionFactor(double leftCutoff, double rightCutoff)
{
    /// @todo TextReaderIterator from ODB library interprets NULL as 0 rather
    /// then a missing value.

    return (leftCutoff == odb::MISSING_VALUE_REAL) || (rightCutoff == odb::MISSING_VALUE_REAL)
        ? 1.0 : min(1.0, 0.5 + 0.25 * ((leftCutoff + rightCutoff) / 2.0));
}

} // namespace

ErrorStatistics::ErrorStatistics()
  : ErrorLookupTable(),
    useHuber_(true)
{}

ErrorStatistics::~ErrorStatistics()
{}

void ErrorStatistics::loadFromFile(const std::string& errorStatisticsFile)
{
    ErrorStatistics& self = *this;

    odb::TextReader reader(errorStatisticsFile);
    odb::TextReader::iterator it = reader.begin();

    Entry entry(it->columns());
    entry.wrap(const_cast<double*>(it->data()));

    std::vector<double> levels;
    std::vector<double> errors;


    int codeType = entry.codeType();
    int varNo = entry.varNo();
    int geoArea  = entry.geoArea();

    for (; it != reader.end(); ++it)
    {
        entry.wrap(const_cast<double*>(it->data()));
        
        bool isNewReport = (entry.codeType() != codeType) ||
                           (entry.varNo() != varNo) ||
                           (entry.geoArea()  != geoArea);

        if (isNewReport == true)
        {
            self[varNo][codeType][geoArea] = ErrorProfile(levels.begin(), levels.end(), errors.begin());
            levels.resize(0);
            errors.resize(0);
        }

        ASSERT(entry.verticalCoordinateType() == VerticalCoordinateType::PRESSURE);

        double error = entry.prescribedError();

        if (useHuber_ == true)
            error *= computeReductionFactor(entry.huberLeftCutoff(),
                                            entry.huberRightCutoff());

        /// @todo Introduce an @c 'obs_error_weight' column in the error statistics
        /// file rather than hardcoding weights in the ErrorStatistics class.

        if (entry.varNo() == VarNo::GEOPOTENTIAL)
        {
            error = error != odb::MISSING_VALUE_REAL ? error * GRAVITY: error;

            double weight = 1.0;

            if (entry.codeType() == CodeType::AUTOMATIC_LAND_SYNOP)
            {
                weight = 0.75;
            }
            else if (entry.codeType() == CodeType::SHIP_SYNOP ||
                entry.codeType() == CodeType::ABBREV_SHIP_SYNOP ||
                entry.codeType() == CodeType::REDUCED_SHIP_SYNOP)
            {
                if (useHuber_)
                    weight = 0.84;
                else
                    weight = 0.71;
            }
            else if (entry.codeType() == CodeType::AUTOMATIC_SHIP_SYNOP)
            {
                weight = 0.42;
            }

            error = (error != odb::MISSING_VALUE_REAL) ? error * weight: odb::MISSING_VALUE_REAL;
        }

        levels.push_back(log(entry.verticalCoordinate()));
        errors.push_back(error);

        codeType = entry.codeType();
        varNo = entry.varNo();
        geoArea = entry.geoArea();
    }

    self[varNo][codeType][geoArea] = ErrorProfile(levels.begin(), levels.end(), errors.begin());

    fillGeoAreas(); 
    assignSurfacePressureErrors();
}

void ErrorStatistics::assignSurfacePressureErrors()
{
    ErrorStatistics& self = *this;

    typedef CodeTypeLookupTable< GeoAreaLookupTable<ErrorProfile> > Table;

    Table& gt = self[VarNo::GEOPOTENTIAL];
    Table& st = self[VarNo::SURFACE_PRESSURE];

    for (CodeTypeTable::const_iterator it = CodeTypeTable::begin();
            it != CodeTypeTable::end(); ++it)
    {
        for (GeoAreaTable::const_iterator ia = GeoAreaTable::begin();
                ia != GeoAreaTable::end(); ++ia)
        {
            int codeType = *it;
            int geoArea  = *ia;
            ErrorProfile& gp = gt[codeType][geoArea];
            ErrorProfile& sp = st[codeType][geoArea];

            if (gp.size() != 0) sp = gp * 1.225;
        }
    }
}

void ErrorStatistics::fillGeoAreas()
{
    ErrorStatistics& self = *this;

    for (VarNoTable::const_iterator iv = VarNoTable::begin();
            iv != VarNoTable::end(); ++iv)
    {
        for (CodeTypeTable::const_iterator ic = CodeTypeTable::begin();
                ic != CodeTypeTable::end(); ++ic)
        {
            for (GeoAreaTable::const_iterator ia = GeoAreaTable::begin();
                    ia != GeoAreaTable::end(); ++ia)
            {
                int varNo = *iv;
                int codeType = *ic;
                int geoArea  = *ia;

                ErrorProfile& global = self[varNo][codeType][GeoArea::GLOBAL];
                ErrorProfile& local = self[varNo][codeType][geoArea];

                if (geoArea != GeoArea::GLOBAL && local.size() == 0 && global.size() != 0)
                    local = global;
            }
        }
    }
}

int ErrorStatistics::identifyGeoArea(double lat, double lon) const
{
    utils::GeoArea area11(80.0, -170.0, 30.0, -50.0);
    utils::GeoArea area12(70.0, -30.0, 45.0, 20.0);
    utils::GeoArea area31(10.0, -90.0, -60.0, -30.0);
    utils::GeoArea area32(30.0, -20.0, -40.0, 60.0);

    if (area11.contains(lat, lon) || area12.contains(lat, lon))
        return GeoArea::NORTH_AMERICA_AND_EUROPE;
    else if (area31.contains(lat, lon) || area32.contains(lat, lon))
        return GeoArea::REST;
    else
        return GeoArea::AFRICA_ARABIA_AND_SOUTH_AMERICA;
}

double ErrorStatistics::lookup(int codeType, int varNo, double latitude,
        double longitude, double verticalCoordinate) const
{
    // int geoArea = identifyGeoArea(latitude, longitude);
    int geoArea = 0;

    bool hasVerticalCoordinate = (verticalCoordinate != odb::MISSING_VALUE_REAL);

    if (hasVerticalCoordinate)
        return (*this)[varNo][codeType][geoArea](log(verticalCoordinate));
    else
        return odb::MISSING_VALUE_REAL;
}

} // namespace cope
