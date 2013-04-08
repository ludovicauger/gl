subroutine map_reportype(groupid, satid, bufrtype,subtype,obstype,codetype,sensor,reportype,satinst, accumulation_length)
use parkind1, only : JPIM, JPRB
implicit none
integer(kind=JPIM),intent(out)   :: groupid
integer(kind=JPIM), intent(in)   :: sensor, satid
integer(kind=JPIM), intent(in)   :: bufrtype, subtype, obstype, codetype
integer(kind=JPIM), intent(in), OPTIONAL  :: accumulation_length
integer(kind=JPIM), intent(out)  :: reportype, satinst
end subroutine map_reportype
