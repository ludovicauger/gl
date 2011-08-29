Interface
!     Compute Optical parameters for aerosols and clouds
Subroutine rttov_opdpscattir_tl( &
      & nchannels   , &! in
      & nprofiles   , &! in
      & nlevels     , &! in
      & channels    , &! in
      & lprofiles   , &! in
      & aux         , &! in
      & aux_tl      , &! inout
      & profiles    , &! in
      & profiles_tl , &
      & coef        , &
      & coef_scatt_ir,&
      & raytracing  , &
      & raytracing_tl,&
      & transmission_scatt_ir,&
      & transmission_scatt_ir_tl,&
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_tl,&
      & optp        , &
      & ircld,        &
      & ircld_tl,     &
      & addaerosl,    &
      & addclouds)      ! out 

!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
!
!     Method:
!     See: User's manual and scientific report for RTIASI-5
!          (Available from EUMETSAT)
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1           30/07/2004   Marco Matricardi. ECMWF.
!     1.1         05/02/2007   Removed polarisation R Saunders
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
      type(profile_type)   , intent(in)  :: profiles_tl(nprofiles)
      Type(profile_aux)    , intent(in)  :: aux( nprofiles )
      Type(profile_aux)    , intent(inout)  :: aux_tl( nprofiles )
      type(rttov_coef   )  , intent(in)  :: coef
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_tl      
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir_stream
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream_tl
      type(rttov_coef_scatt_ir) , intent(in)  :: coef_scatt_ir
      Type(rttov_optpar_ir), intent(in)  :: optp
      Type(ircld_type)                   :: ircld(nprofiles)
      Type(ircld_type)                   :: ircld_tl(nprofiles)
      
      Type(raytracing_type),intent(in)   :: raytracing(nprofiles)
      Type(raytracing_type),intent(inout):: raytracing_tl(nprofiles)

!     End of subroutine arguments

      END SUBROUTINE rttov_opdpscattir_tl
End Interface 
