Interface
Subroutine rttov_alloc_trans_scatt_ir( errorstatus,transmission_scatt_ir,nchannels, &
   nlevels,asw,nstreams,stream,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & transmission_scatt_ir_Type, &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Integer(Kind=jpim), Intent(in) :: nchannels            
  Type( transmission_scatt_ir_Type ), Intent (inout)  :: transmission_scatt_ir
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Integer(Kind=jpim), Intent(in), Optional :: nstreams
  Logical, Intent(in), Optional :: stream
  Logical, Intent(in), Optional :: init
  Type(blob_type), Intent(inout), Optional :: blob
End Subroutine
End Interface
