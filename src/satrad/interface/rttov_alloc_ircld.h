Interface
Subroutine rttov_alloc_ircld( errorstatus,nircld,irclds,nlevels,asw,&
  addaerosl,addclouds,init,blob)
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & ircld_Type,     &
        & blob_type
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nircld               ! 
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Type( ircld_Type ), Intent (inout)     :: irclds
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: addclouds
  Logical, Intent(in), optional :: addaerosl
  Logical, Intent(in), optional :: init
  Type(blob_type) , Intent(inout), Optional :: blob
End Subroutine
End Interface
