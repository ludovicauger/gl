Interface
Subroutine rttov_alloc_predictor (errorstatus,npredictors,predictors, &
  & coef,asw,addsolar,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :       &
        & rttov_coef ,          &
        & predictors_Type,       &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: npredictors
  Type( predictors_Type ), Intent (inout)     :: predictors
  Type( rttov_coef ), Intent (in) :: coef
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in) :: addsolar( npredictors )
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob
End Subroutine
End Interface
