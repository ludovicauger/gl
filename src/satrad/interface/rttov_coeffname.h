Interface
Subroutine rttov_coeffname (errorstatus, instrument, coeffname,aerosl,clouds, lbinary)
  Use rttov_const, Only :   &
        & errorstatus_success ,&
        & errorstatus_fatal   ,&
        & nplatforms          ,&
        & ninst               ,&
        & inst_name           ,&
        & platform_name 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Logical,Optional,          Intent (in) ::aerosl
  Logical,Optional,          Intent (in) ::clouds
  Integer(Kind=jpim), Intent (in) :: instrument(3)  ! (platform, sat_id, inst) numbers
  Logical, Optional, Intent (in) :: lbinary         ! if binary file wanted
  Integer(Kind=jpim), Intent (out)       :: errorstatus! return code
  Character (*), Intent (out) :: coeffname  ! filename of the coefficient file
End Subroutine
End Interface
