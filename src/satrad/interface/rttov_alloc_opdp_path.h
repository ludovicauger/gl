Interface
Subroutine rttov_alloc_opdp_path (errorstatus,opdp_path,nlevels, &
  & nchannels,asw,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :       &
        & rttov_coef_scatt_ir , &
        & opdp_path_Type,         &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nlevels
  Integer(Kind=jpim), Intent(in) :: nchannels
  Type( opdp_path_Type ), Intent (inout)     :: opdp_path
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob
End Subroutine
End Interface
