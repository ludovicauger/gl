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

!INTF

!     End of subroutine arguments

!       Local scalars:

       integer(Kind=jpim)  :: i,j,freq,prof,chan
       real (Kind=jprb)    :: sincsi
       real (Kind=jprb)    :: coscsi
       complex (Kind=jprb) :: crefpar
       complex (Kind=jprb) :: crefparj
       complex (Kind=jprb) :: crefperp
       complex (Kind=jprb) :: crefperpj
       complex (Kind=jprb) :: sincsi1
       complex (Kind=jprb) :: coscsi1
       real (Kind=jprb)    :: sincsi_k
       real (Kind=jprb)    :: coscsi_k
       complex (Kind=jprb) :: crefpar_k
       complex (Kind=jprb) :: crefparj_k
       complex (Kind=jprb) :: crefperp_k
       complex (Kind=jprb) :: crefperpj_k
       complex (Kind=jprb) :: sincsi1_k
       complex (Kind=jprb) :: coscsi1_k  

!       Local arrays:
       complex (Kind=jprb) :: waopc(nchannels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----End of header-------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_FRESNEL_K',0_jpim,ZHOOK_HANDLE)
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

            crefpar_k  =fresnrefl_k(i)*0.5*crefparj
            crefparj_k =fresnrefl_k(i)*0.5*crefpar
            crefperp_k =fresnrefl_k(i)*0.5*crefperpj
            crefperpj_k=fresnrefl_k(i)*0.5*crefperp

            crefperp_k =crefperp_k+conjg(crefperpj_k)

            crefperpj_k=0

            coscsi_k =crefperp_k/(coscsi+waopc(i)*coscsi1)
            coscsi1_k=-crefperp_k*waopc(i)                                 / &
                     & (coscsi+waopc(i)*coscsi1)  
            coscsi_k =coscsi_k-crefperp_k*(coscsi-waopc(i)*coscsi1)       / &
                             & (coscsi+waopc(i)*coscsi1)**2 
            coscsi1_k=coscsi1_k-crefperp_k*waopc(i)                       * &
                              & (coscsi-waopc(i)*coscsi1)                      / &
                              & (coscsi+waopc(i)*coscsi1)**2 

            crefperp_k=0

            crefpar_k=crefpar_k+conjg(crefparj_k)

            crefparj_k=0

             
            coscsi_k=coscsi_k-crefpar_k*waopc(i)/(waopc(i)                * &
                   & coscsi+coscsi1) 
            coscsi1_k=coscsi1_k+crefpar_k/(waopc(i)*coscsi+coscsi1)
            coscsi_k =coscsi_k+crefpar_k*waopc(i)                         * &
                            & (-coscsi1+waopc(i)*coscsi)                       / &
                            & (waopc(i)*coscsi+coscsi1)**2 
            coscsi1_k=coscsi1_k+crefpar_k*(-coscsi1+waopc(i)*coscsi)      / &
                            & (waopc(i)*coscsi+coscsi1)**2 

            crefpar_k=0

            sincsi1_k=-coscsi1_k*sincsi1/sqrt(1-sincsi1**2)

            coscsi1_k=0

            sincsi_k =sincsi1_k*(1/waopc(i))

            sincsi1_k=0

            sunglint_k(i)%omega=sunglint_k(i)%omega+sincsi_k*cos(sunglint(prof)%omega)
            sunglint_k(i)%omega=sunglint_k(i)%omega-coscsi_k*sin(sunglint(prof)%omega)

            sincsi_k=0
            coscsi_k=0
            

          endif
        endif
      enddo                                 !End of channel loop

IF (LHOOK) CALL DR_HOOK('RTTOV_FRESNEL_K',1_jpim,ZHOOK_HANDLE)
     End subroutine rttov_fresnel_k 
