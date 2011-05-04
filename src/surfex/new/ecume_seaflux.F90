MODULE MODI_ECUME_SEAFLUX
  INTERFACE 
    SUBROUTINE ECUME_SEAFLUX(PZ0SEA,PTA,PEXNA,PRHOA,PSST,PEXNS,PQA,  &
                              PRAIN,PSNOW,PTT,PVMOD,PZREF,PUREF,PPS,  &
                              PQSAT,PSFTH,PSFTQ,PUSTAR,PCD,PCDN,PCH,  &
                              PCE,PRI,PRESA,PZ0HSEA)
!
    REAL, DIMENSION(:), INTENT(INOUT)    :: PTA   ! air temperature at atm. level (K)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PQA   ! air humidity at atm. level (kg/kg)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PEXNA ! Exner function at atm. level
    REAL, DIMENSION(:), INTENT(INOUT)    :: PRHOA ! air density at atm. level
    REAL, DIMENSION(:), INTENT(INOUT)    :: PVMOD ! module of wind at atm. wind level (m/s)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PZREF ! atm. level for temp. and humidity (m)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PUREF ! atm. level for wind (m)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PSST  ! Sea Surface Temperature (K)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PEXNS ! Exner function at sea surface
    REAL, DIMENSION(:), INTENT(INOUT)    :: PPS   ! air pressure at sea surface (Pa)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PRAIN ! precipitation rate (kg/s/m2)
    REAL, DIMENSION(:), INTENT(INOUT)    :: PSNOW ! snow rate (kg/s/m2)
    REAL,               INTENT(IN)       :: PTT   ! temperature of freezing point
    REAL, DIMENSION(:), INTENT(INOUT)    :: PZ0SEA! roughness length over the ocean
    REAL, DIMENSION(:), INTENT(OUT)      :: PSFTH ! heat flux (W/m2)
    REAL, DIMENSION(:), INTENT(OUT)      :: PSFTQ ! water flux (kg/m2/s)
    REAL, DIMENSION(:), INTENT(OUT)      :: PUSTAR! friction velocity (m/s)
    REAL, DIMENSION(:), INTENT(OUT)      :: PQSAT ! humidity at saturation
    REAL, DIMENSION(:), INTENT(OUT)      :: PCD   ! heat drag coefficient
    REAL, DIMENSION(:), INTENT(OUT)      :: PCDN  ! momentum drag coefficient
    REAL, DIMENSION(:), INTENT(OUT)      :: PCH   ! neutral momentum drag coefficient
    REAL, DIMENSION(:), INTENT(OUT)      :: PCE   !transfer coef. for latent heat flux
    REAL, DIMENSION(:), INTENT(OUT)      :: PRI   ! Richardson number
    REAL, DIMENSION(:), INTENT(OUT)      :: PRESA ! aerodynamical resistance
    REAL, DIMENSION(:), INTENT(OUT)      :: PZ0HSEA ! heat roughness length
!
    END SUBROUTINE ECUME_SEAFLUX
  END INTERFACE 
END MODULE MODI_ECUME_SEAFLUX
!############################################################################
    SUBROUTINE ECUME_SEAFLUX(PZ0SEA,PTA,PEXNA,PRHOA,PSST,PEXNS,PQA,  &
                              PRAIN,PSNOW,PTT,PVMOD,PZREF,PUREF,PPS,  &
                              PQSAT,PSFTH,PSFTQ,PUSTAR,PCD,PCDN,PCH,  &
                              PCE,PRI,PRESA,PZ0HSEA) 
!     #######################################################################
!
!
!!****  *ECUME_SEAFLUX*  
!!
!!    PURPOSE
!!    -------
!     
!      Calculate the sea surface fluxes with modified bulk algorithm COARE:  
!
!      Calculates the surface fluxes of heat, moisture, and momentum over
!      sea surface with Unified Turbulent fluxes parameterization with calibration 
!      multi-campaign of neutral transfer coefficient from
!      ALBATROS dataset (exp. POMME, CATCH, FETCH, SEMAPHORE, EQUALANT99)
! 
!      based on water_flux computation for sea ice
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!      
!!    REFERENCE
!!    ---------
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Météo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     18/03/2005
!!      Modified        08/2009 B. Decharme
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!!
USE MODI_ICE_SEA_FLUX
USE MODI_ECUME_FLUX
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PTA   ! air temperature at atm. level (K)
REAL, DIMENSION(:), INTENT(INOUT)    :: PQA   ! air humidity at atm. level (kg/kg)
REAL, DIMENSION(:), INTENT(INOUT)    :: PEXNA ! Exner function at atm. level
REAL, DIMENSION(:), INTENT(INOUT)    :: PRHOA ! air density at atm. level
REAL, DIMENSION(:), INTENT(INOUT)    :: PVMOD ! module of wind at atm. wind level (m/s)
REAL, DIMENSION(:), INTENT(INOUT)    :: PZREF ! atm. level for temp. and humidity (m)
REAL, DIMENSION(:), INTENT(INOUT)    :: PUREF ! atm. level for wind (m)
REAL, DIMENSION(:), INTENT(INOUT)    :: PSST  ! Sea Surface Temperature (K)
REAL, DIMENSION(:), INTENT(INOUT)    :: PEXNS ! Exner function at sea surface
REAL, DIMENSION(:), INTENT(INOUT)    :: PPS   ! air pressure at sea surface (Pa)
REAL, DIMENSION(:), INTENT(INOUT)    :: PRAIN ! precipitation rate (kg/s/m2)
REAL, DIMENSION(:), INTENT(INOUT)    :: PSNOW ! snow rate (kg/s/m2)
REAL,               INTENT(IN)       :: PTT   ! temperature of freezing point
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PZ0SEA! roughness length over the ocean
!                                                                                 
!  surface fluxes : latent heat, sensible heat, friction fluxes
REAL, DIMENSION(:), INTENT(OUT)      :: PSFTH ! heat flux (W/m2)
REAL, DIMENSION(:), INTENT(OUT)      :: PSFTQ ! water flux (kg/m2/s)
REAL, DIMENSION(:), INTENT(OUT)      :: PUSTAR! friction velocity (m/s)
!
! diagnostics
REAL, DIMENSION(:), INTENT(OUT)      :: PQSAT ! humidity at saturation
REAL, DIMENSION(:), INTENT(OUT)      :: PCD   ! heat drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCDN  ! momentum drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCH   ! neutral momentum drag coefficient
REAL, DIMENSION(:), INTENT(OUT)      :: PCE   !transfer coef. for latent heat flux
REAL, DIMENSION(:), INTENT(OUT)      :: PRI   ! Richardson number
REAL, DIMENSION(:), INTENT(OUT)      :: PRESA ! aerodynamical resistance
REAL, DIMENSION(:), INTENT(OUT)      :: PZ0HSEA ! heat roughness length

!
!
!*      0.2    declarations of local variables
!

REAL, DIMENSION(:), ALLOCATABLE      :: ZW_TA   ! air temperature at atm. level (K)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_QA   ! air humidity at atm. level (kg/kg)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_EXNA ! Exner function at atm. level
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_RHOA ! air density at atm. level
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_VMOD ! module of wind at atm. wind level (m/s)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_ZREF ! atm. level for temp. and humidity (m)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_UREF ! atm. level for wind (m)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_SST  ! Sea Surface Temperature (K)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_EXNS ! Exner function at sea surface
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_PS   ! air pressure at sea surface (Pa)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_RAIN !precipitation rate (kg/s/m2)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_SNOW !snow rate (kg/s/m2)
!
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_Z0SEA! roughness length over the ocean
!                                                                                 
!  surface fluxes : latent heat, sensible heat, friction fluxes
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_SFTH ! heat flux (W/m2)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_SFTQ ! water flux (kg/m2/s)
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_USTAR! friction velocity (m/s)
!
! diagnostics
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_QSAT ! humidity at saturation
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_CD   ! heat drag coefficient
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_CDN  ! momentum drag coefficient
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_CH   ! neutral momentum drag coefficient
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_CE   !transfer coef. for latent heat flux
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_RI   ! Richardson number
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_RESA ! aerodynamical resistance
REAL, DIMENSION(:), ALLOCATABLE      :: ZW_Z0HSEA ! heat roughness length
INTEGER                              :: ISIZE_ICE,ISIZE_WATER ! number of points of sea ice 
                                                              ! and of water sea
REAL, DIMENSION(SIZE(PSST))          :: ZMASK
INTEGER, DIMENSION(:), ALLOCATABLE   :: IR_WATER, IR_ICE
INTEGER                              :: J1,J2,JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!       1.     Create Masks for ice and water sea
!              ------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_ECUME_SEAFLUX:ECUME_SEAFLUX',0,ZHOOK_HANDLE)
ZMASK(:)=PSST(:)-PTT
ISIZE_WATER=COUNT(ZMASK(:)>=0.)
ISIZE_ICE=SIZE(PSST(:))-ISIZE_WATER
!
ALLOCATE(IR_WATER(ISIZE_WATER))
ALLOCATE(IR_ICE(ISIZE_ICE))
!
IR_WATER(:)=0
IR_ICE(:)=0
J1=0
J2=0
!
DO JJ=1,SIZE(PSST(:))
  IF (ZMASK(JJ) >=0.0 ) THEN
    J1 = J1 + 1
    IR_WATER(J1)= JJ
  ELSE
    J2 = J2 + 1
    IR_ICE(J2)= JJ
  ENDIF
END DO
!
!-------------------------------------------------------------------------------
!
!       2.      water sea : call to ECUME_FLUX
!              ------------------------------------------------
IF (ISIZE_WATER > 0 ) THEN 
  CALL PACK_SEA_ICE(ISIZE_WATER,IR_WATER)
!
  CALL ECUME_FLUX(ZW_Z0SEA,ZW_TA,ZW_EXNA,ZW_RHOA,ZW_SST,ZW_EXNS,&
         ZW_QA,ZW_VMOD,ZW_ZREF,ZW_UREF,ZW_PS,ZW_QSAT,ZW_SFTH,ZW_SFTQ,ZW_USTAR,&
         ZW_CD,ZW_CDN,ZW_CH,ZW_CE,ZW_RI,ZW_RESA,ZW_RAIN,ZW_Z0HSEA) 
  CALL UNPACK_SEA_ICE(ISIZE_WATER,IR_WATER)
!
END IF

!
!-------------------------------------------------------------------------------
!
!       3.      sea ice : call to ICE_SEA_FLUX
!              ------------------------------------
IF (ISIZE_ICE > 0 ) THEN 
  CALL PACK_SEA_ICE(ISIZE_ICE,IR_ICE)
!
  CALL ICE_SEA_FLUX(ZW_Z0SEA,ZW_TA,ZW_EXNA,ZW_RHOA,ZW_SST,ZW_EXNS,ZW_QA,ZW_RAIN,ZW_SNOW,  &
          ZW_VMOD,ZW_ZREF,ZW_UREF,ZW_PS,ZW_QSAT,ZW_SFTH,ZW_SFTQ,ZW_USTAR,ZW_CD, &
          ZW_CDN,ZW_CH,ZW_RI,ZW_RESA,ZW_Z0HSEA) 
!
 CALL UNPACK_SEA_ICE(ISIZE_ICE,IR_ICE)
!
END IF
!
!-------------------------------------------------------------------------------
!
!       4.      deallocation
!              -------------
!
DEALLOCATE(IR_WATER)
DEALLOCATE(IR_ICE)
IF (LHOOK) CALL DR_HOOK('MODI_ECUME_SEAFLUX:ECUME_SEAFLUX',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
CONTAINS
SUBROUTINE PACK_SEA_ICE(KSIZE,KMASK)
INTEGER, INTENT(IN)               :: KSIZE
INTEGER, INTENT(IN), DIMENSION(:) :: KMASK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! input arguments:
!
IF (LHOOK) CALL DR_HOOK('MODI_ECUME_SEAFLUX:PACK_SEA_ICE',0,ZHOOK_HANDLE)
ALLOCATE (ZW_TA(KSIZE))
ALLOCATE ( ZW_QA(KSIZE))
ALLOCATE (ZW_EXNA(KSIZE))
ALLOCATE ( ZW_RHOA(KSIZE))
ALLOCATE ( ZW_VMOD(KSIZE))
ALLOCATE ( ZW_ZREF(KSIZE))
ALLOCATE ( ZW_UREF(KSIZE))
ALLOCATE ( ZW_SST(KSIZE))
ALLOCATE ( ZW_EXNS(KSIZE))
ALLOCATE ( ZW_PS(KSIZE))
ALLOCATE ( ZW_QSAT(KSIZE))
ALLOCATE ( ZW_RAIN(KSIZE))
ALLOCATE ( ZW_SNOW(KSIZE))
ALLOCATE ( ZW_Z0SEA(KSIZE))
ALLOCATE ( ZW_SFTH(KSIZE))
ALLOCATE ( ZW_SFTQ(KSIZE))
ALLOCATE ( ZW_USTAR(KSIZE))
ALLOCATE ( ZW_CD(KSIZE))
ALLOCATE ( ZW_CDN(KSIZE))
ALLOCATE ( ZW_CH(KSIZE))
ALLOCATE (ZW_CE(KSIZE))
ALLOCATE (ZW_RI(KSIZE))
ALLOCATE (ZW_RESA(KSIZE))
ALLOCATE (ZW_Z0HSEA(KSIZE))

DO JJ=1, KSIZE
  ZW_TA(JJ)   = PTA(KMASK(JJ))
  ZW_QA(JJ)   = PQA(KMASK(JJ))
  ZW_EXNA(JJ) = PEXNA(KMASK(JJ))
  ZW_RHOA(JJ) = PRHOA(KMASK(JJ))
  ZW_VMOD(JJ) = PVMOD(KMASK(JJ))
  ZW_ZREF(JJ) = PZREF(KMASK(JJ)) 
  ZW_UREF(JJ) = PUREF(KMASK(JJ))
  ZW_SST(JJ)  = PSST(KMASK(JJ))
  ZW_EXNS(JJ) = PEXNS(KMASK(JJ)) 
  ZW_PS(JJ)   = PPS(KMASK(JJ))
  ZW_QSAT(JJ)   = PQSAT(KMASK(JJ))
  ZW_RAIN(JJ) = PRAIN(KMASK(JJ))
  ZW_SNOW(JJ) = PSNOW(KMASK(JJ))
  ZW_Z0SEA(JJ)= PZ0SEA(KMASK(JJ))
  ZW_SFTH(JJ) = PSFTH(KMASK(JJ))
  ZW_SFTQ(JJ) = PSFTQ(KMASK(JJ))
  ZW_USTAR(JJ) = PUSTAR(KMASK(JJ))
  ZW_CD(JJ) = PCD(KMASK(JJ))
  ZW_CDN(JJ) = PCDN(KMASK(JJ))
  ZW_CH(JJ) = PCH(KMASK(JJ)) 
  ZW_CE(JJ) = PCE(KMASK(JJ))
  ZW_RI(JJ) = PRI(KMASK(JJ))
  ZW_RESA(JJ) = PRESA(KMASK(JJ))
  ZW_Z0HSEA(JJ) = PZ0HSEA(KMASK(JJ))
END DO
IF (LHOOK) CALL DR_HOOK('MODI_ECUME_SEAFLUX:PACK_SEA_ICE',1,ZHOOK_HANDLE)
!
END SUBROUTINE PACK_SEA_ICE
!
 SUBROUTINE UNPACK_SEA_ICE(KSIZE,KMASK)
INTEGER, INTENT(IN)               :: KSIZE
INTEGER, INTENT(IN), DIMENSION(:) :: KMASK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! 
IF (LHOOK) CALL DR_HOOK('MODI_ECUME_SEAFLUX:UNPACK_SEA_ICE',0,ZHOOK_HANDLE)
DO JJ=1, KSIZE
  PTA(KMASK(JJ))   = ZW_TA(JJ)
  PQA(KMASK(JJ))   = ZW_QA(JJ) 
  PEXNA(KMASK(JJ)) = ZW_EXNA(JJ) 
  PRHOA(KMASK(JJ)) = ZW_RHOA(JJ)
  PVMOD(KMASK(JJ)) = ZW_VMOD(JJ) 
  PZREF(KMASK(JJ)) = ZW_ZREF(JJ) 
  PUREF(KMASK(JJ)) = ZW_UREF(JJ) 
  PSST(KMASK(JJ))  = ZW_SST(JJ) 
  PEXNS(KMASK(JJ)) = ZW_EXNS(JJ) 
  PPS(KMASK(JJ))   = ZW_PS(JJ)
  PQSAT(KMASK(JJ))   = ZW_QSAT(JJ)
  PRAIN(KMASK(JJ)) = ZW_RAIN(JJ)
  PSNOW(KMASK(JJ)) = ZW_SNOW(JJ)
  PZ0SEA(KMASK(JJ))= ZW_Z0SEA(JJ)
  PSFTH(KMASK(JJ)) = ZW_SFTH(JJ) 
  PSFTQ(KMASK(JJ)) = ZW_SFTQ(JJ) 
  PUSTAR(KMASK(JJ))= ZW_USTAR(JJ)
  PCD(KMASK(JJ))   = ZW_CD(JJ) 
  PCDN(KMASK(JJ))  = ZW_CDN(JJ) 
  PCH(KMASK(JJ))   = ZW_CH(JJ)
  PCE(KMASK(JJ))   = ZW_CE(JJ)
  PRI(KMASK(JJ))   = ZW_RI(JJ) 
  PRESA(KMASK(JJ)) = ZW_RESA(JJ) 
  PZ0HSEA(KMASK(JJ)) = ZW_Z0HSEA(JJ) 
END DO
!
DEALLOCATE (ZW_TA)
DEALLOCATE ( ZW_QA)
DEALLOCATE (ZW_EXNA)
DEALLOCATE ( ZW_RHOA)
DEALLOCATE ( ZW_VMOD)
DEALLOCATE ( ZW_ZREF)
DEALLOCATE ( ZW_UREF )
DEALLOCATE ( ZW_SST)
DEALLOCATE ( ZW_EXNS)
DEALLOCATE ( ZW_PS)
DEALLOCATE ( ZW_QSAT)
DEALLOCATE ( ZW_RAIN)
DEALLOCATE ( ZW_SNOW)
DEALLOCATE ( ZW_Z0SEA)
DEALLOCATE ( ZW_SFTH)
DEALLOCATE ( ZW_SFTQ)
DEALLOCATE ( ZW_USTAR)
DEALLOCATE ( ZW_CD)
DEALLOCATE ( ZW_CDN)
DEALLOCATE ( ZW_CH)
DEALLOCATE (ZW_CE)
DEALLOCATE (ZW_RI)
DEALLOCATE (ZW_RESA)
DEALLOCATE (ZW_Z0HSEA)
IF (LHOOK) CALL DR_HOOK('MODI_ECUME_SEAFLUX:UNPACK_SEA_ICE',1,ZHOOK_HANDLE)
!
END SUBROUTINE UNPACK_SEA_ICE
!  
END SUBROUTINE ECUME_SEAFLUX
