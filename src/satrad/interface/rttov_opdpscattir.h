Interface
!!    Compute Optical parameters for aerosols and clouds                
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

!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
!     Module used:

      Use rttov_types, Only :          &
!     Imported Type Definitions:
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
!     Imported parameters:
     & jpim,jprb 

      Use rttov_const, Only :   &
!     Imported parameters:
     & pi,deg2rad,jpazn,e00,t00,ti

      implicit none

!       Scalar arguments with intent in:
      logical, intent(in) :: addclouds 
      logical, intent(in) :: addaerosl
      integer, intent(in) :: nprofiles
      integer, intent(in) :: nchannels 
      integer, intent(in) :: nlevels  
      integer, intent(in) :: channels(nchannels)
      integer, intent(in) :: lprofiles(nchannels)

!       Array arguments with intent in:

      type(profile_type)   , intent(inout)              :: profiles(nprofiles)
      Type(profile_aux)    , intent(inout)              :: aux( nprofiles )
      type(rttov_coef   )  , intent(in)                 :: coef
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
      type(rttov_coef_scatt_ir) , intent(in)            :: coef_scatt_ir
      Type(rttov_optpar_ir), intent(in)                 :: optp
      Type(ircld_type)                                  :: ircld(nprofiles)
      Type(raytracing_type),intent(inout)               :: raytracing(nprofiles)

END SUBROUTINE rttov_opdpscattir 
End Interface
