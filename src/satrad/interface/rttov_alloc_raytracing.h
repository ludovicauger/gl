Interface
Subroutine rttov_alloc_raytracing (errorstatus,nraytracings,raytracings,nlevels, &
  & asw,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :       &
        & rttov_coef_scatt_ir , &
        & raytracing_Type,      &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nraytracings          
  Integer(Kind=jpim), Intent(in) :: nlevels              
  Type( raytracing_Type ), Intent (inout)     :: raytracings
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob
End Subroutine
End Interface
