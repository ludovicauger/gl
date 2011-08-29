Interface
!
       subroutine rttov_fresnel_k(                      &
       & nchannels,                                       &
       & channels,                                        &
       & nprofiles,                                       &
       & lprofiles,                                       &
       & profiles,                                        &
       & coef,                                            &
       & sunglint,                                        &
       & sunglint_k,                                      &
       & fresnrefl,                                       &
       & fresnrefl_k) 

!     Description:
!     Compute sea surface emissivity for radiative transfer calculations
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
!     2            14/03/2002  Original Code. M. Matricardi. ECMWF.
!     3            15/07/2003  RTIASI-4. M. Matricardi. ECMWF.
!                              Rewritten to include the computation of the
!                              Fresnel reflectivity for a flat water surface
!     4            06/12/2005  Modified intent of sunglint_k (R Saunders)
!     5            05/02/2007  Remove polarisation (R Saunders)
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!     Module used:

  Use rttov_const, Only : &
        & pi           ,  &
        & surftype_land, &
        & surftype_seaice,&
        & surftype_sea,   &
        & watertype_fresh_water, &
        & watertype_ocean_water 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     Imported Type Definitions:
      Use rttov_types, Only :   &
      & profile_Type         ,   &
      & rttov_coef           ,   &
      & sunglint_type 

!     Imported parameters:
      Use parkind1   , Only :   &
     & jpim,jprb 

USE PARKIND1  ,ONLY : JPRB
      IMPLICIT NONE

!     Subroutine arguments:
!       Scalar arguments with intent in:
       integer(Kind=jpim), intent(in) :: nchannels
       integer(Kind=jpim), intent(in) :: nprofiles
       integer(Kind=jpim), intent(in) :: lprofiles(nchannels)
       integer(Kind=jpim), intent(in) :: channels(nchannels)

!       Direct array arguments with intent in:
       type(profile_type)    ,intent(in)   :: profiles  (nprofiles)
       type(sunglint_type),intent(in)      :: sunglint  (nprofiles)
       type(sunglint_type),intent(inout)   :: sunglint_k(nchannels)
       type(rttov_coef)      ,intent(in)   :: coef
       Real   (Kind=jprb)    ,intent(in)   :: fresnrefl (nchannels)

!       Tangent linear array arguments with intent out:
       Real   (Kind=jprb), intent(in):: fresnrefl_k(nchannels)

!     End of subroutine arguments
End Subroutine rttov_fresnel_k
End Interface
