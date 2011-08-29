Interface
Subroutine rttov_alloc_prof (errorstatus,nprof,profiles,nlevels, &
  & coef_scatt_ir,asw,addaerosl,addclouds,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :       &
        & rttov_coef_scatt_ir , &
        & profile_Type,         &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nprof                ! number of profiles
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Type( profile_Type ), Intent (inout)     :: profiles(nprof)! profiles
  Type( rttov_coef_scatt_ir ), Intent (in) :: coef_scatt_ir
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: addclouds
  Logical, Intent(in), optional :: addaerosl
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob
End Subroutine
End Interface
