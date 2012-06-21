Interface
Subroutine rttov_alloc_rad (errorstatus,nchannels,radiance,nlevels,asw)
  Use rttov_const, Only :     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
     & radiance_type  
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus  ! return code
  Integer(Kind=jpim), Intent(in) :: nchannels        ! number of channels
  Integer(Kind=jpim), Intent(in) :: nlevels          ! number of levels
  Type(radiance_Type), Intent (inout) :: radiance    ! radiances
  Integer(Kind=jpim), Intent(in) :: asw              ! 1=allocate, 0=deallocate
End Subroutine
End Interface
