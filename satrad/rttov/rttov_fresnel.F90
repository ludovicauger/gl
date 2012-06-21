!     Compute sea surface emissivity for radiative transfer calculations
      subroutine rttov_fresnel(                                                &
      & nchannels,                                                               &
      & channels,                                                                &
      & nprofiles,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & coef,                                                                    &
      & sunglint,                                                             &
      & fresnrefl) 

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
!                              Fresnel reflectivity for a flat water surface
!     4            29/01/2007  Removed polarisation R Saunders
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

!INTF

!     End of subroutine arguments

!       Local parameters:

!       Local scalars:
      integer(Kind=jpim)  :: i,j,chan,prof
      real (Kind=jprb)    :: sincsi
      real (Kind=jprb)    :: coscsi
      complex (Kind=jprb) :: crefpar
      complex (Kind=jprb) :: crefparj
      complex (Kind=jprb) :: crefperp
      complex (Kind=jprb) :: crefperpj
      complex (Kind=jprb) :: sincsi1
      complex (Kind=jprb) :: coscsi1      

!       Local arrays
      complex (Kind=jprb) :: waopc(nchannels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-----End of header-------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('RTTOV_FRESNEL',0_jpim,ZHOOK_HANDLE)
      do i=1,nchannels                         !Loop over channels.
        chan=channels(i)
        prof=lprofiles(i)
        if(profiles(prof)%addsolar)then
          if(profiles(prof)%skin%surftype==surftype_sea)then  !Water surface type
            if(profiles(prof)%skin%watertype==watertype_fresh_water)then
              waopc(i)=coef%woc_waopc_fw(chan)
            else if (profiles(prof)%skin%watertype==watertype_ocean_water)then
              waopc(i)=coef%woc_waopc_ow(chan)
            endif 

!-------Compute Fresnel  sunglint for a flat water surface-------------------

            coscsi=cos(sunglint(prof)%omega)
            sincsi=sin(sunglint(prof)%omega)
            sincsi1=(1/waopc(i)*sincsi)
            coscsi1=sqrt(1-sincsi1**2)
            crefpar=-(waopc(i)*coscsi-coscsi1)/                      &
            & (waopc(i)*coscsi+coscsi1)            
            crefparj=conjg(crefpar)
            crefperp=(coscsi-waopc(i)*coscsi1)/                      &
            & (coscsi+waopc(i)*coscsi1) 
            crefperpj=conjg(crefperp)
            fresnrefl(i)=0.5*(crefpar*crefparj+crefperp*crefperpj)
          endif
        endif
      enddo                           

IF (LHOOK) CALL DR_HOOK('RTTOV_FRESNEL',1_jpim,ZHOOK_HANDLE)
End subroutine rttov_fresnel 
