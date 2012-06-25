Interface
!     Compute sea surface emissivity for radiative transfer calculations
      subroutine rttov_fresnel_tl(                                             &
      & nchannels,                                                               &
      & channels,                                                                &
      & nprofiles,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & coef,                                                                    &
      & sunglint,                                                                &
      & sunglint_tl,                                                             &
      & fresnrefl,                                                               &
      & fresnrefl_tl) 

!     Description:
!     Set up surface emissivities for all channels and all
!     profiles.
!
!     Method:
!     See K.MASUDA,T.TAKASHIMA,Y.TAKAYAMA.
!     Emissivity of pure water and sea waters for the
!     sea surface in the infrared window regions.
!     Remote Sensing of Environment 24:313-329 (1988)
!
!     Owner:
!     EUMETSAT       
!
!     History:
!     Version      Date        Comment
!     1            21/03/99.   Original Code. M. Matricardi. ECMWF.
!     2            14/03/2002  M. Matricardi. ECMWF.
!                              Rewritten in free format FORTRAN90.
!     3            15/07/2003  RTIASI-4. M. Matricardi. ECMWF.
!                              Rewritten to include the computation of the
!                              Fresnel reflectivity for a flat watersurface
!     4            05/02/2007  Removed polarisation index (R Saunders)
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!     Module used:

  Use rttov_const, Only : &
        & pi           , &
        & surftype_land, &
        & surftype_seaice,&
        & surftype_sea,   &
        & watertype_fresh_water, &
        & watertype_ocean_water 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      Use rttov_types, Only :   &
!     Imported Type Definitions:
      & profile_Type         ,   &
      & rttov_coef           ,   &
      & sunglint_type 

      Use parkind1   , Only :   &
!     Imported parameters:
     & jpim,jprb 

      IMPLICIT NONE

!     Subroutine arguments:

!       Scalar arguments with intent in:
       integer(Kind=jpim), intent(in):: nchannels
       integer(Kind=jpim), intent(in):: channels(nchannels)
       integer(Kind=jpim), intent(in):: nprofiles
       integer(Kind=jpim), intent(in):: lprofiles(nchannels)

!       Direct array arguments with intent in: 
      type(profile_type)    ,intent(in)   :: profiles   (nprofiles)
      type(sunglint_type),intent(in)      :: sunglint(nprofiles)
      type(sunglint_type),intent(in)      :: sunglint_tl(nprofiles)
      type(rttov_coef)      ,intent(in)   :: coef
      Real   (Kind=jprb)    ,intent(in)   :: fresnrefl(nchannels)

!       Tangent linear array arguments with intent out:
      Real   (Kind=jprb), intent(out):: fresnrefl_tl(nchannels)

!     End of subroutine arguments
End Subroutine rttov_fresnel_tl
End Interface 
