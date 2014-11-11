/// @file   DopplerWindLidarPreprocessor.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_filters_DopplerWindLidarPreprocessor_H
#define cope_filters_DopplerWindLidarPreprocessor_H

#include "cope/utils/Accessors.h"
#include "cope/core/ReportFilter.h"
#include "cope/core/Report.h"
#include "cope/utils/Whitelist.h"
#include "cope/filters/InitialValidator.h"
#include "cope/filters/InstrumentTypeAssigner.h"
#include "cope/filters/FinalObsErrorAssigner.h"
#include "cope/filters/WhitelistFilter.h"
#include "cope/filters/FinalChecker.h"

namespace odb { class MetaData; }

namespace cope {

/// Preprocesses Doppler Wind Lidar observation reports.
///
/// @warning Since Doppler Wind Lindar observations are presently not used,
/// this class could not be tested and will probably not work off-hand.
/// @ingroup filters

class DopplerWindLidarPreprocessor : public ReportFilter
{
    typedef EntryMaker<LevelAccessor, ReportRdbFlagAccessor,
            VerticalCoordinateAccessor, VerticalCoordinateTypeAccessor,
            DatumStatusAccessor, DatumRdbFlagAccessor,
            StationAltitudeAccessor> Entry;
public:
    DopplerWindLidarPreprocessor(const odb::MetaData& metaData);
    void loadSettings(const Settings& settings) {}
    Report& operator()(Report& report);

private:
    void preprocess(Report& report);
    static void assignVerticalCoordinate(Entry& entry);
    static void validate(Entry& entry);

private:
    Entry entry_;
    Whitelist whitelist_;
    InitialValidator initialValidator_;
    InstrumentTypeAssigner instrumentTypeAssigner_;
    FinalObsErrorAssigner finalObsErrorAssigner_;
    WhitelistFilter whitelistFilter_;
    FinalChecker finalChecker_;
};

} // namespace cope

#endif // cope_filters_DopplerWindLidarPreprocessor_H
