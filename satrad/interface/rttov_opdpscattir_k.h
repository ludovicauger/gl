Interface
Subroutine rttov_opdpscattir_k( &
      & nchannels   , &! in
      & nprofiles   , &! in
      & nlevels     , &! in
      & channels    , &! in
      & lprofiles   , &! in
      & aux         , &! in
      & aux_k       , &! inout
      & profiles    , &! in
      & profiles_k  , &
      & coef        , &
      & coef_scatt_ir,&
      & raytracing  , &
      & raytracing_k ,&
      & transmission_scatt_ir,&
      & transmission_scatt_ir_k ,&
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_k ,&
      & optp        , &
      & ircld,        &
      & ircld_k ,     &
      & addaerosl,    &
      & addclouds) 
      Use rttov_types, Only :   &
      & rttov_coef           ,   &
      & profile_Type         ,   &
      & raytracing_type      ,   &
      & transmission_scatt_ir_type       ,   &
      & rttov_coef_scatt_ir  ,   &
      & rttov_optpar_ir      ,   &
      & profile_aux          ,   &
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
      type(profile_type)   , intent(in)  :: profiles(nprofiles)
      type(profile_type)   , intent(inout)  :: profiles_k(nchannels)
      Type(profile_aux)    , intent(in)  :: aux( nprofiles )
      Type(profile_aux)    , intent(inout)  :: aux_k( nchannels )
      type(rttov_coef   )  , intent(in)  :: coef
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_k
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir_stream
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream_k
      type(rttov_coef_scatt_ir) , intent(in)  :: coef_scatt_ir
      Type(rttov_optpar_ir), intent(in)  :: optp
      Type(ircld_type)                   :: ircld
      Type(ircld_type)                   :: ircld_k
      Type(raytracing_type),intent(in)   :: raytracing
      Type(raytracing_type),intent(inout):: raytracing_k
End Subroutine
End Interface
