SUBROUTINE SMOS_OBSOP (KSTART,KEND,KPROMA,KLEVS,KPOL,KANG,&  ! in    : dimensions, pol, angle  
                      &  yd_smos_phys_fw, yd_smos_tb)        ! in/out: 2d/3d fields, fw TB
!**** Observation operator (land emission model) for passive microwave TB modelling 
!     low-frequencies (<20 GHz)
!     J. Munoz Sabater   ECMWF    Oct 2009
!     SMOS_OBSOP is called from EC_PHYS (ifs/phys_ec/) through smos_screen
!     Modifications:
!         June-2010 -- J. Munoz Sabater --- Correct TB from Faraday effect
!         Oct -2010 -- J. Munoz Sabater --- Add loop over incidence angle, thus
!                                           an obs is monitored per angular bin and grid point
!         Nov -2014 -- J. Munoz Sabater --- Mixed-layer surface temperature introduced in the forward operator
!**** MODULES
!* KIND     
 USE PARKIND1, ONLY: JPIM, JPRB
 USE YOMHOOK , ONLY: LHOOK, DR_HOOK
!* IFS
 USE YOMSMOS , ONLY: SMOS_PHYS_TYPE, SMOS_TB_TYPE, & 
                   & SMOS_ACTIVE, SMOS_ACTIVE_SEA
 USE YOMCMEMTYPES  
 IMPLICIT NONE
!* Common variables
 INTEGER (KIND=JPIM)  , INTENT (IN)    :: KSTART, KEND, KPROMA, KLEVS, KPOL, KANG
 TYPE (SMOS_PHYS_TYPE), INTENT (INOUT) :: YD_SMOS_PHYS_FW (KPROMA)
 TYPE (SMOS_TB_TYPE)  , INTENT (INOUT) :: YD_SMOS_TB      (KPROMA)
! Local variables
 INTEGER (KIND=JPIM) :: IPROF, INPROF, I
 INTEGER (KIND=JPIM), DIMENSION (KPROMA) :: JPROF

 REAL (KIND=JPRB), DIMENSION (KPROMA,KLEVS) :: ZPHYS_SM_FW, ZPHYS_ST_FW
 REAL (KIND=JPRB), DIMENSION (KPROMA)   :: ZPHYS_SKT_FW, ZPHYS_T2M_FW, ZPHYS_TLK_FW,&
        & ZPHYS_SNDT_FW, ZPHYS_SNDP_FW, ZPHYS_LAIH_FW,&
        & ZPHYS_LAIL_FW, ZPHYS_FCH_FW,  ZPHYS_FCL_FW, &
        & ZPHYS_ANG_FW, ZPHYS_OR_FW,  ZPHYS_LSM_FW,   &
        & ZPHYS_FAR, ZPHYS_GEO, ZPHYS_ROT_ANG
 INTEGER (KIND=JPIM), DIMENSION (KPROMA) ::  IPHYS_VEGTH_FW, IPHYS_VEGTL_FW, IPHYS_STP_FW 
 REAL (KIND=JPRB), DIMENSION(2)        :: ZRAD_TB_FW
 REAL (KIND=JPRB), DIMENSION(KPROMA)   :: ZTBXX, ZTBYY
 REAL(KIND=JPRB),  DIMENSION(KPROMA,2) :: ZOUTPUT

 REAL(KIND=JPRB), PARAMETER            :: ZPICONV = (3.141592653589793 / 180.)

! adjustment variables
 REAL (KIND=JPRB) :: ZHOOK_HANDLE

!* INTERFACES
!#include "cmem_alloc_types.intfb.h" 
!#include "cmem_main.intfb.h"
!#include "cmem_dealloc_types.intfb.h"

 IF (LHOOK) CALL DR_HOOK ('SMOS_OBSOP',0,ZHOOK_HANDLE)
   
!* Extract active profiles
 INPROF    = 0
 JPROF (:) = 0

  DO I = KSTART, KEND
    IF ( YD_SMOS_TB (I) % SCREEN (KPOL,KANG) == SMOS_ACTIVE .OR. &
       & YD_SMOS_TB (I) % SCREEN (KPOL,KANG) == SMOS_ACTIVE_SEA) THEN 
     INPROF = INPROF + 1
     JPROF (INPROF) = I
     ZPHYS_SM_FW    (INPROF,1:KLEVS) = YD_SMOS_PHYS_FW (I) % SM (1:KLEVS)
     ZPHYS_ST_FW    (INPROF,1:KLEVS) = YD_SMOS_PHYS_FW (I) % ST (1:KLEVS)
     ZPHYS_SKT_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % SKT
     ZPHYS_T2M_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % T2M
     ZPHYS_TLK_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % TLK
     ZPHYS_SNDT_FW  (INPROF) = YD_SMOS_PHYS_FW (I) % SNDT
     ZPHYS_SNDP_FW  (INPROF) = YD_SMOS_PHYS_FW (I) % SNDP
     ZPHYS_LAIH_FW  (INPROF) = YD_SMOS_PHYS_FW (I) % LAIH
     ZPHYS_LAIL_FW  (INPROF) = YD_SMOS_PHYS_FW (I) % LAIL
     ZPHYS_FCH_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % FCH
     ZPHYS_FCL_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % FCL
     IPHYS_VEGTH_FW (INPROF) = YD_SMOS_PHYS_FW (I) % VEGTH
     IPHYS_VEGTL_FW (INPROF) = YD_SMOS_PHYS_FW (I) % VEGTL

     ZPHYS_OR_FW    (INPROF) = YD_SMOS_PHYS_FW (I) % OR
     ZPHYS_LSM_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % LSM
     IPHYS_STP_FW   (INPROF) = YD_SMOS_PHYS_FW (I) % STP

     ZPHYS_ANG_FW   (INPROF) = YD_SMOS_TB      (I) % ANG (KPOL,KANG)
     ZPHYS_FAR      (INPROF) = YD_SMOS_TB      (I) % FAR (KPOL,KANG)
     ZPHYS_GEO      (INPROF) = YD_SMOS_TB      (I) % GEO (KPOL,KANG)
     ZPHYS_ROT_ANG  (INPROF) = ZPHYS_FAR (INPROF) + ZPHYS_GEO (INPROF)
   ENDIF
  ENDDO  

 IF (INPROF > 0) THEN
    !* ALLOCATE CMEM variables (enable THREADS saving)
    !  call cmem_alloc_types (inprof, zd_cmem_block)
    !* CALL CMEM
    DO I=1,INPROF
       CALL CMEM_MAIN(KLEVS,1       ,& ! in: soil levels, profiles
           ! & zd_cmem_block               ,& ! inout: allocated cmem variables 
            & ZPHYS_SM_FW    (I,:) ,& ! in: soil moisture 
            & ZPHYS_ST_FW    (I,:) ,& ! in: soil temperature
            & ZPHYS_SKT_FW   (I)   ,& ! in: skin temperature
            & ZPHYS_T2M_FW   (I)   ,& ! in: 2m temperature
            & ZPHYS_TLK_FW   (I)   ,& ! in: mixed-layer lake temperature
            & ZPHYS_SNDT_FW  (I)   ,& ! in: snow density
            & ZPHYS_SNDP_FW  (I)   ,& ! in: snow depth
            & ZPHYS_LAIH_FW  (I)   ,& ! in: LAI high vegetation
            & ZPHYS_LAIL_FW  (I)   ,& ! in: LAI low vegetation
            & ZPHYS_FCH_FW   (I)   ,& ! in: fraction cover high vegetation
            & ZPHYS_FCL_FW   (I)   ,& ! in: fraction cover low vegetation
            & IPHYS_VEGTH_FW (I)   ,& ! in: high vegetation type
            & IPHYS_VEGTL_FW (I)   ,& ! in: low vegetation type
            & ZPHYS_OR_FW    (I)   ,& ! in: geopotential at surface (orography)
            & ZPHYS_LSM_FW   (I)   ,& ! in: land-sea mask
            & IPHYS_STP_FW   (I)   ,& ! in: soil type
            & ZPHYS_ANG_FW   (I)   ,& ! in: incidence angle
            & ZRAD_TB_FW     (:) )    ! out: TB's

             ZOUTPUT(I,:) = ZRAD_TB_FW(:)
    ENDDO
    !* DEALLOCATE CMEM variables 
    !   call cmem_dealloc_types (zd_cmem_block)

   !* Restore to kproma-array     
   DO IPROF = 1, INPROF
      I = JPROF (IPROF)

       ! Correction from Faraday rotation effect. Produce par [TBXX TBYY]
       ! First approximation 
         ZTBXX(IPROF) = COS(ZPHYS_ROT_ANG(IPROF)*ZPICONV)**2 * ZOUTPUT (IPROF,1) + &
                      & SIN(ZPHYS_ROT_ANG(IPROF)*ZPICONV)**2 * ZOUTPUT (IPROF,2)
         ZTBYY(IPROF) = SIN(ZPHYS_ROT_ANG(IPROF)*ZPICONV)**2 * ZOUTPUT (IPROF,1) + &
                      & COS(ZPHYS_ROT_ANG(IPROF)*ZPICONV)**2 * ZOUTPUT (IPROF,2)
        
        ! Store forward
        IF (KPOL == 0) YD_SMOS_TB (I) % FW (KPOL,KANG) = ZTBXX (IPROF) ! H-pol in antenna
        IF (KPOL == 1) YD_SMOS_TB (I) % FW (KPOL,KANG) = ZTBYY (IPROF) ! V-pol in antenna
   ENDDO
 
 ENDIF
       
 IF (LHOOK) CALL DR_HOOK ('SMOS_OBSOP',1,ZHOOK_HANDLE)        
    
END SUBROUTINE SMOS_OBSOP
