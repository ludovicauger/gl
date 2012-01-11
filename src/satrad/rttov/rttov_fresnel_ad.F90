!     Compute sea surface emissivity for radiative transfer calculations
      subroutine rttov_fresnel_ad(                                             &
      & nchannels,                                                               &
      & channels,                                                                &
      & nprofiles,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & coef,                                                                    &
      & sunglint,                                                                &
      & sunglint_ad,                                                             &
      & fresnrefl,                                                               &
      & fresnrefl_ad) 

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
!     2            14/03/2002  Original Code. M. Matricardi. ECMWF.
!     3            15/07/2003  RTIASI-4. M. Matricardi. ECMWF.
!                              Rewritten to include the computation of the
!                              Fresnel reflectivity for a flat water surface
!     4            06/12/2005  Modified intent to inout for sunglint_ad (R Saunders)
!     5            05/02/2007  Removed polarisation indices (R Saunders)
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
      type(sunglint_type),intent(inout)   :: sunglint_ad(nprofiles)
      type(rttov_coef)      ,intent(in)   :: coef
      Real   (Kind=jprb)    ,intent(in)   :: fresnrefl(nchannels)

!       Tangent linear array arguments with intent out:
      Real   (Kind=jprb), intent(in):: fresnrefl_ad(nchannels)

!INTF

!     End of subroutine arguments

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
      real (Kind=jprb)    :: sincsi_ad
      real (Kind=jprb)    :: coscsi_ad
      complex (Kind=jprb) :: crefpar_ad
      complex (Kind=jprb) :: crefparj_ad
      complex (Kind=jprb) :: crefperp_ad
      complex (Kind=jprb) :: crefperpj_ad
      complex (Kind=jprb) :: sincsi1_ad
      complex (Kind=jprb) :: coscsi1_ad
      

!       Local arrays:
      complex (Kind=jprb) :: waopc(nchannels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----End of header-------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_FRESNEL_AD',0_jpim,ZHOOK_HANDLE)
      do i=1,nchannels 
        chan=channels(i)
        prof=lprofiles(i)
        if(profiles(prof)%addsolar)then
    
          if(profiles(prof)%skin%surftype==surftype_sea)then  !Water surface type

            if(profiles(prof)%skin%watertype==watertype_fresh_water)then
              waopc(i)=coef%woc_waopc_fw(chan)
            else if (profiles(prof)%skin%watertype==watertype_ocean_water)then
              waopc(i)=coef%woc_waopc_ow(chan)
            endif
!-------Compute infrared sunglint for a flat water surface-------------------

!-------Compute direct quantities-----------------------------------------------
            coscsi=cos(sunglint(prof)%omega)
            sincsi=sin(sunglint(prof)%omega)

            sincsi1=(1/waopc(i))*sincsi
            coscsi1=sqrt(1-sincsi1**2)

            crefpar=-(waopc(i)*coscsi-coscsi1)/                                &
            & (waopc(i)*coscsi+coscsi1) 

            crefparj=conjg(crefpar)

            crefperp=(coscsi-waopc(i)*coscsi1)/                                &
            & (coscsi+waopc(i)*coscsi1) 

            crefperpj=conjg(crefperp)
!-------------------------------------------------------------------------------

            crefpar_ad  =fresnrefl_ad(i)*0.5*crefparj
            crefparj_ad =fresnrefl_ad(i)*0.5*crefpar
            crefperp_ad =fresnrefl_ad(i)*0.5*crefperpj
            crefperpj_ad=fresnrefl_ad(i)*0.5*crefperp

            crefperp_ad =crefperp_ad+conjg(crefperpj_ad)

            crefperpj_ad=0

            coscsi_ad =crefperp_ad/(coscsi+waopc(i)*coscsi1)
            coscsi1_ad=-crefperp_ad*waopc(i)                                 / &
                     & (coscsi+waopc(i)*coscsi1)  
            coscsi_ad =coscsi_ad-crefperp_ad*(coscsi-waopc(i)*coscsi1)       / &
                             & (coscsi+waopc(i)*coscsi1)**2 
            coscsi1_ad=coscsi1_ad-crefperp_ad*waopc(i)                       * &
                              & (coscsi-waopc(i)*coscsi1)                      / &
                              & (coscsi+waopc(i)*coscsi1)**2 

            crefperp_ad=0

            crefpar_ad=crefpar_ad+conjg(crefparj_ad)

            crefparj_ad=0

             
            coscsi_ad=coscsi_ad-crefpar_ad*waopc(i)/(waopc(i)                * &
                   & coscsi+coscsi1) 
            coscsi1_ad=coscsi1_ad+crefpar_ad/(waopc(i)*coscsi+coscsi1)
            coscsi_ad =coscsi_ad+crefpar_ad*waopc(i)                         * &
                            & (-coscsi1+waopc(i)*coscsi)                       / &
                            & (waopc(i)*coscsi+coscsi1)**2 
            coscsi1_ad=coscsi1_ad+crefpar_ad*(-coscsi1+waopc(i)*coscsi)      / &
                            & (waopc(i)*coscsi+coscsi1)**2 

            crefpar_ad=0

            sincsi1_ad=-coscsi1_ad*sincsi1/sqrt(1-sincsi1**2)

            coscsi1_ad=0

            sincsi_ad =sincsi1_ad*(1/waopc(i))

            sincsi1_ad=0

            sunglint_ad(prof)%omega=sunglint_ad(prof)%omega+sincsi_ad*cos(sunglint(prof)%omega)
            sunglint_ad(prof)%omega=sunglint_ad(prof)%omega-coscsi_ad*sin(sunglint(prof)%omega)

            sincsi_ad=0
            coscsi_ad=0         

          endif
        endif
      enddo                                 !End of channel loop

IF (LHOOK) CALL DR_HOOK('RTTOV_FRESNEL_AD',1_jpim,ZHOOK_HANDLE)
      end subroutine rttov_fresnel_ad 
