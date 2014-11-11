/// @file   ObsGroupTable.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/table/ObsGroupTable.h"
#include "cope/columns/ObsGroup.h"
#include "cope/utils/MakeVector.h"

using namespace std;

namespace cope {

const vector<int> ObsGroupTable::codes_ = MakeVector<int>

    (ObsGroup::HIRS)
    (ObsGroup::AMSUA)
    (ObsGroup::AMSUB)
    (ObsGroup::MHS)
    (ObsGroup::GEOS)
    (ObsGroup::RESAT)
    (ObsGroup::MERIS)
    (ObsGroup::GPSRO)
    (ObsGroup::SATOB)
    (ObsGroup::SCATT)
    (ObsGroup::SSMI_ALLSKY)
    (ObsGroup::IASI)
    (ObsGroup::AIRS)
    (ObsGroup::SSMIS_ALLSKY)
    (ObsGroup::TMI_ALLSKY)
    (ObsGroup::AMSRE_ALLSKY)
    (ObsGroup::CONV)
    (ObsGroup::SURFCONV)
    (ObsGroup::SMOS)
    (ObsGroup::WINDSAT_ALLSKY)
    (ObsGroup::AMSUA_ALLSKY)
    (ObsGroup::AMSRE)
    (ObsGroup::TMI)
    (ObsGroup::SSMIS)
    (ObsGroup::GBRADAR)
    (ObsGroup::MWHS)
    (ObsGroup::MWTS)
    (ObsGroup::MWRI_ALLSKY)
    (ObsGroup::IRAS)
    (ObsGroup::MSU)
    (ObsGroup::SSU)
    (ObsGroup::VTPR1)
    (ObsGroup::VTPR2)
    (ObsGroup::TEST);

} // namespace cope
