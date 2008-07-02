Interface
Subroutine rttov_readcoeffs  (&
       & errorstatus,   &! out
       & aerosl,        &
       & clouds,        &
       & coef,          &! out
       & coef_scatt_ir, &! out
       & optp,          &
       & instrument,    &! in Optional
       & kmyproc,       &! in Optional
       & kioproc,       &! in Optional
       & file_id,       &! in Optional
       & file_id_scatt_ir, &! in Optional
       & file_id_optp,     &! in Optional
       & channels      ) ! in Optional 
  Use rttov_const, Only :   &
        & version             ,&
        & release             ,&
        & minor_version       ,&
        & errorstatus_info    ,&
        & errorstatus_success ,&
        & errorstatus_fatal 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef,          &
        & rttov_coef_scatt_ir, &
        & rttov_optpar_ir 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Logical                     , Intent(in) :: aerosl
  Logical                     , Intent(in) :: clouds
  Integer(Kind=jpim), Optional, Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Optional, Intent(in) :: kioproc  ! procs dedicated for io
  Integer(Kind=jpim), Optional, Intent (in) :: instrument(3)  ! (platform, satellite identification, instrument) number
  Integer(Kind=jpim), Optional, Intent (in) :: file_id      ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: file_id_scatt_ir  ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: file_id_optp      ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: channels(:)      ! list of channels to extract
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code
  Type( rttov_coef ), Intent (out) :: coef   ! coefficients
  Type( rttov_coef_scatt_ir),Intent (out) :: coef_scatt_ir
  Type( rttov_optpar_ir),Intent (out)     :: optp
End Subroutine
End Interface
