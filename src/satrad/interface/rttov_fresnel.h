Interface
      subroutine rttov_fresnel(     &
      nchannels,                    &
      channels,                     &
      nprofiles,                    &
      lprofiles,                    &
      profiles,                     &
      coef,                         &
      sunglint,                     &
      fresnrefl)
!
!     Module used:

  Use rttov_const, Only : &
       & pi           , &
       & surftype_land, &
       & surftype_seaice,&
       & surftype_sea,   &
       & watertype_fresh_water, &
       & watertype_ocean_water

      Use rttov_types, Only :   &
!     Imported Type Definitions:
     & profile_Type         ,   &
     & rttov_coef           ,   &
     & sunglint_type

      Use parkind1   , Only :   &
!     Imported parameters:
     &jpim,jprb

      implicit none

!     Subroutine arguments:

!       Scalar arguments with intent in:
       integer(Kind=jpim), intent(in):: nchannels
       integer(Kind=jpim), intent(in):: channels(nchannels)
       integer(Kind=jpim), intent(in):: nprofiles
       integer(Kind=jpim), intent(in):: lprofiles(nchannels)

!       Array arguments with intent in: 

      type(profile_type)    ,intent(in)   :: profiles(nprofiles)
      type(sunglint_type)   ,intent(inout):: sunglint(nprofiles)
      type(rttov_coef)      ,intent(in)   :: coef

!       Array arguments with intent out

      Real   (Kind=jprb), intent(out):: fresnrefl(nchannels) 
      
      End subroutine rttov_fresnel 
End Interface
