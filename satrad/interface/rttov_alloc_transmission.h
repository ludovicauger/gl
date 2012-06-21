Interface
Subroutine rttov_alloc_transmission (errorstatus,transmission,nlevels,nchannels, &
  & asw,nstreams,calc,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :       &
        & transmission_Type,         &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Type(transmission_type), Intent(inout) :: transmission
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Integer(Kind=jpim), Intent(in) :: nchannels
  Integer(Kind=jpim), Intent(in), Optional :: nstreams
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: calc
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob
End Subroutine
End Interface
