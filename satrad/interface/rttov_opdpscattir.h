Interface
Subroutine rttov_opdpscattir(       &
      & nchannels   ,                &! in
      & nprofiles   ,                &! in
      & nlevels     ,                &! in
      & channels    ,                &! in
      & lprofiles   ,                &! in
      & aux         ,                &! in
      & profiles    ,                &! in
      & coef        ,                &
      & coef_scatt_ir,               &
      & raytracing  ,                &
      & transmission_scatt_ir,       &
      & transmission_scatt_ir_stream,&
      & optp,                        &
      & ircld,                       &
      & addaerosl,                   &
      & addclouds )      ! out 
      Use rttov_types, Only :          &
      & rttov_coef           ,        &
      & profile_Type         ,        &
      & raytracing_type      ,        &
      & transmission_scatt_ir_type,   &
      & rttov_coef_scatt_ir  ,        &
      & rttov_optpar_ir      ,        &
      & profile_aux          ,        &
      & ircld_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      Use parkind1   , Only :   &
     & jpim,jprb 
      Use rttov_const, Only :   &
     & pi,deg2rad,jpazn,e00,t00,ti
      implicit none
      logical, intent(in) :: addclouds 
      logical, intent(in) :: addaerosl
      integer(kind=jpim), intent(in) :: nprofiles
      integer(kind=jpim), intent(in) :: nchannels 
      integer(kind=jpim), intent(in) :: nlevels  
      integer(kind=jpim), intent(in) :: channels(nchannels)
      integer(kind=jpim), intent(in) :: lprofiles(nchannels)
      type(profile_type)   , intent(inout)              :: profiles(nprofiles)
      Type(profile_aux)    , intent(inout)              :: aux( nprofiles )
      type(rttov_coef   )  , intent(in)                 :: coef
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
      type(rttov_coef_scatt_ir) , intent(in)            :: coef_scatt_ir
      Type(rttov_optpar_ir), intent(in)                 :: optp
      Type(ircld_type)                                  :: ircld
      Type(raytracing_type),intent(inout)               :: raytracing
End Subroutine
End Interface
