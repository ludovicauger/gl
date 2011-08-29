Interface
!     Set up aerosols optical parameters for a climatological profile   
Subroutine rttov_opdpscattir_ad( &
      & nchannels   , &! in
      & nprofiles   , &! in
      & nlevels     , &! in
      & channels    , &! in
      & lprofiles   , &! in
      & aux         , &! in
      & aux_ad      , &! inout
      & profiles    , &! in
      & profiles_ad , &
      & coef        , &
      & coef_scatt_ir,&
      & raytracing  , &
      & raytracing_ad,&
      & transmission_scatt_ir,&
      & transmission_scatt_ir_ad,&
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_ad,&
      & optp        , &
      & ircld,        &
      & ircld_ad,     &
      & addaerosl,    &
      & addclouds) 

!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
!
!     Method:
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1           01/6/2004    Marco Matricardi. ECMWF.
!     1.1         05/02/2007   Removed polarisation index R Saunders
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!     Module used:


      Use rttov_types, Only :   &
!     Imported Type Definitions:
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
!     Imported parameters:
     & jpim,jprb 

      Use rttov_const, Only :   &
!     Imported parameters:
     & pi,deg2rad,jpazn,e00,t00,ti 

USE PARKIND1  ,ONLY : JPRB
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

      type(profile_type)   , intent(in)  :: profiles(nprofiles)
      type(profile_type)   , intent(inout)  :: profiles_ad(nprofiles)
      Type(profile_aux)    , intent(in)  :: aux( nprofiles )
      Type(profile_aux)    , intent(inout)  :: aux_ad( nprofiles )
      type(rttov_coef   )  , intent(in)  :: coef
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_ad
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir_stream
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream_ad
      type(rttov_coef_scatt_ir) , intent(in)  :: coef_scatt_ir
      Type(rttov_optpar_ir), intent(in)  :: optp
      Type(ircld_type)                   :: ircld(nprofiles)
      Type(ircld_type)                   :: ircld_ad(nprofiles)

      Type(raytracing_type),intent(in)   :: raytracing(nprofiles)
      Type(raytracing_type),intent(inout):: raytracing_ad(nprofiles)

!     End of subroutine arguments
End Subroutine rttov_opdpscattir_ad
End Interface
