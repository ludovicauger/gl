#include "hirlam_external"

if ( NANDAT < 20081209 ) then
#include "hirlam_blacklist.b.data_selection_before20081209"
#include "hirlam_blacklist.b.monthly_before20081209"
elif ( NANDAT >= 20081209 and NANDAT < 20140601 ) then
#include "hirlam_blacklist.b.data_selection_from20081209_to_20140601"
#include "hirlam_blacklist.b.monthly_from20081209_to_20140601"
elif ( NANDAT >= 20140601 ) then
#include "hirlam_blacklist.b.data_selection_after_20140601"
#include "hirlam_blacklist.b.monthly_recent"
endif;
