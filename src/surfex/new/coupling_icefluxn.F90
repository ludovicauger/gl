!     #######################################################################
SUBROUTINE COUPLING_ICEFLUX_n(KI, KSW, PTA, PEXNA, PRHOA, PTICE, PEXNS,     &
                               PQA, PRAIN, PSNOW, PWIND, PZREF, PUREF,       &
                               PPS, PTWAT, PTT, PSFTH, PSFTQ                 ) 
!     #######################################################################
!
!!****  *COUPLING_ICEFLUX_n * - Driver of the ICE_FLUX scheme   
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     B. DECHARME 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2010
!!---------------------------------------------------------------------
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_ICE_SEA_FLUX
! 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,             INTENT(IN)  :: KI        ! number of points
INTEGER,             INTENT(IN)  :: KSW       ! number of short-wave spectral bands
!
REAL, DIMENSION(KI), INTENT(IN)  :: PTA       ! air temperature forcing               (K)
REAL, DIMENSION(KI), INTENT(IN)  :: PEXNA     ! Exner function at atm. level
REAL, DIMENSION(KI), INTENT(IN)  :: PRHOA     ! air density                           (kg/m3)
REAL, DIMENSION(KI), INTENT(IN)  :: PTICE     ! Ice Surface Temperature
REAL, DIMENSION(KI), INTENT(IN)  :: PEXNS     ! Exner function at sea surface
REAL, DIMENSION(KI), INTENT(IN)  :: PQA       ! air humidity forcing                  (kg/m3)
REAL, DIMENSION(KI), INTENT(IN)  :: PRAIN     ! liquid precipitation                  (kg/m2/s)
REAL, DIMENSION(KI), INTENT(IN)  :: PSNOW     ! snow precipitation                    (kg/m2/s)
REAL, DIMENSION(KI), INTENT(IN)  :: PWIND     ! module of wind at atm. wind level
REAL, DIMENSION(KI), INTENT(IN)  :: PZREF     ! atm. level for temp. and humidity
REAL, DIMENSION(KI), INTENT(IN)  :: PUREF     ! atm. level for wind
REAL, DIMENSION(KI), INTENT(IN)  :: PPS       ! pressure at atmospheric model surface (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PTWAT     ! Water Surface Temperature
REAL,                INTENT(IN)  :: PTT       ! temperature of freezing point
!
REAL, DIMENSION(KI), INTENT(OUT) :: PSFTH     ! flux of heat                          (W/m2)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFTQ     ! flux of water vapor                   (kg/m2/s)
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE  :: ZTA       ! air temperature forcing               (K)
REAL, DIMENSION(:), ALLOCATABLE  :: ZEXNA     ! Exner function at atm. level
REAL, DIMENSION(:), ALLOCATABLE  :: ZRHOA     ! air density                           (kg/m3)
REAL, DIMENSION(:), ALLOCATABLE  :: ZTICE     ! Ice Surface Temperature
REAL, DIMENSION(:), ALLOCATABLE  :: ZEXNS     ! Exner function at sea surface
REAL, DIMENSION(:), ALLOCATABLE  :: ZQA       ! air humidity forcing                  (kg/m3)
REAL, DIMENSION(:), ALLOCATABLE  :: ZRR       ! liquid precipitation                  (kg/m2/s)
REAL, DIMENSION(:), ALLOCATABLE  :: ZRS       ! snow precipitation                    (kg/m2/s)
REAL, DIMENSION(:), ALLOCATABLE  :: ZWIND     ! module of wind at atm. wind level
REAL, DIMENSION(:), ALLOCATABLE  :: ZZREF     ! atm. level for temp. and humidity
REAL, DIMENSION(:), ALLOCATABLE  :: ZUREF     ! atm. level for wind
REAL, DIMENSION(:), ALLOCATABLE  :: ZPS       ! pressure at atmospheric model surface (Pa)
REAL, DIMENSION(:), ALLOCATABLE  :: ZSFTH     ! flux of heat                          (W/m2)
REAL, DIMENSION(:), ALLOCATABLE  :: ZSFTQ     ! flux of water vapor                   (kg/m2/s)

!        
REAL, DIMENSION(:), ALLOCATABLE  :: ZZ0        ! roughness length over the sea ice
REAL, DIMENSION(:), ALLOCATABLE  :: ZQSAT      ! humidity at saturation
REAL, DIMENSION(:), ALLOCATABLE  :: ZUSTAR     ! friction velocity (m/s)
REAL, DIMENSION(:), ALLOCATABLE  :: ZCD        ! Drag coefficient
REAL, DIMENSION(:), ALLOCATABLE  :: ZCDN       ! Neutral Drag coefficient
REAL, DIMENSION(:), ALLOCATABLE  :: ZCH        ! Heat transfer coefficient
REAL, DIMENSION(:), ALLOCATABLE  :: ZRI        ! Richardson number
REAL, DIMENSION(:), ALLOCATABLE  :: ZRESA      ! aerodynamical resistance
REAL, DIMENSION(:), ALLOCATABLE  :: ZZ0H       ! heat roughness length over ice
!
INTEGER, DIMENSION(:), ALLOCATABLE  :: IMASK
INTEGER                             :: JJ, ISIZE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
! Preliminaries:
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('COUPLING_ICEFLUX_N',0,ZHOOK_HANDLE)
PSFTH(:)=0.0
PSFTQ(:)=0.0
!
ALLOCATE(IMASK(KI))
IMASK(:)=0
ISIZE   =0
DO JJ=1,KI
   IF(PTWAT(JJ)<PTT+10.)THEN
     ISIZE=ISIZE+1
     IMASK(ISIZE)=JJ
   ENDIF
ENDDO
!
IF(ISIZE==0)THEN
  DEALLOCATE(IMASK)
  IF (LHOOK) CALL DR_HOOK('COUPLING_ICEFLUX_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
CALL ALLOC_AND_PACK_ICE(ISIZE,IMASK)
!
!-------------------------------------------------------------------------------------
! Fluxes over ice according to Charnock formulae
!--------------------------------------------------------------------------------------
!
CALL ICE_SEA_FLUX(ZZ0, ZTA, ZEXNA, ZRHOA, ZTICE, ZEXNS,     &
                   ZQA, ZRR, ZRS, ZWIND, ZZREF, ZUREF, ZPS,  &
                   ZQSAT, ZSFTH, ZSFTQ, ZUSTAR, ZCD, ZCDN,   &
                   ZCH, ZRI, ZRESA, ZZ0H                     ) 
!                
!-------------------------------------------------------------------------------------
! Outputs:
!-------------------------------------------------------------------------------------
!
CALL DEALLOC_AND_PACK_ICE(ISIZE,IMASK)
!
!-------------------------------------------------------------------------------------
!
DEALLOCATE(IMASK)
IF (LHOOK) CALL DR_HOOK('COUPLING_ICEFLUX_N',1,ZHOOK_HANDLE)
!
!=======================================================================================
!
CONTAINS
!
!=======================================================================================
SUBROUTINE ALLOC_AND_PACK_ICE(KSIZE,KMASK)
INTEGER, INTENT(IN)               :: KSIZE
INTEGER, INTENT(IN), DIMENSION(:) :: KMASK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! input arguments:
!
IF (LHOOK) CALL DR_HOOK('ALLOC_AND_PACK_ICE',0,ZHOOK_HANDLE)
ALLOCATE(ZTA  (KSIZE))
ALLOCATE(ZEXNA(KSIZE))
ALLOCATE(ZRHOA(KSIZE))
ALLOCATE(ZTICE(KSIZE))
ALLOCATE(ZEXNS(KSIZE))
ALLOCATE(ZQA  (KSIZE))
ALLOCATE(ZRR  (KSIZE))
ALLOCATE(ZRS  (KSIZE))
ALLOCATE(ZWIND(KSIZE))
ALLOCATE(ZZREF(KSIZE))
ALLOCATE(ZUREF(KSIZE))
ALLOCATE(ZPS  (KSIZE))
!
DO JJ=1, KSIZE
   ZTA  (JJ) = PTA  (KMASK(JJ))
   ZEXNA(JJ) = PEXNA(KMASK(JJ))
   ZRHOA(JJ) = PRHOA(KMASK(JJ))
   ZTICE(JJ) = PTICE(KMASK(JJ))
   ZEXNS(JJ) = PEXNS(KMASK(JJ))
   ZQA  (JJ) = PQA  (KMASK(JJ))
   ZRR  (JJ) = PRAIN(KMASK(JJ))
   ZRS  (JJ) = PSNOW(KMASK(JJ))
   ZWIND(JJ) = PWIND(KMASK(JJ))
   ZZREF(JJ) = PZREF(KMASK(JJ))
   ZUREF(JJ) = PUREF(KMASK(JJ))
   ZPS  (JJ) = PPS  (KMASK(JJ))
END DO
!
! Local variables :
!
ALLOCATE(ZZ0   (KSIZE))
ALLOCATE(ZQSAT (KSIZE))
ALLOCATE(ZUSTAR(KSIZE))
ALLOCATE(ZCD   (KSIZE))
ALLOCATE(ZCDN  (KSIZE))
ALLOCATE(ZCH   (KSIZE))
ALLOCATE(ZRI   (KSIZE))
ALLOCATE(ZRESA (KSIZE))
ALLOCATE(ZZ0H  (KSIZE))
ALLOCATE(ZSFTH (KSIZE))
ALLOCATE(ZSFTQ (KSIZE))
!
ZZ0   (:) = XUNDEF
ZQSAT (:) = XUNDEF
ZUSTAR(:) = XUNDEF
ZCD   (:) = XUNDEF    
ZCDN  (:) = XUNDEF
ZCH   (:) = XUNDEF
ZRI   (:) = XUNDEF
ZRESA (:) = XUNDEF
ZZ0H  (:) = XUNDEF
ZSFTH (:) = XUNDEF
ZSFTQ (:) = XUNDEF
IF (LHOOK) CALL DR_HOOK('ALLOC_AND_PACK_ICE',1,ZHOOK_HANDLE)
!
END SUBROUTINE ALLOC_AND_PACK_ICE
!=======================================================================================
SUBROUTINE DEALLOC_AND_PACK_ICE(KSIZE,KMASK)
INTEGER, INTENT(IN)               :: KSIZE
INTEGER, INTENT(IN), DIMENSION(:) :: KMASK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! ouput arguments:
!
IF (LHOOK) CALL DR_HOOK('DEALLOC_AND_PACK_ICE',0,ZHOOK_HANDLE)
DO JJ=1, KSIZE
   PSFTH(KMASK(JJ)) = ZSFTH(JJ)
   PSFTQ(KMASK(JJ)) = ZSFTQ(JJ)
END DO
!
DEALLOCATE(ZTA  )
DEALLOCATE(ZEXNA)
DEALLOCATE(ZRHOA)
DEALLOCATE(ZTICE)
DEALLOCATE(ZEXNS)
DEALLOCATE(ZQA  )
DEALLOCATE(ZRR  )
DEALLOCATE(ZRS  )
DEALLOCATE(ZWIND)
DEALLOCATE(ZZREF)
DEALLOCATE(ZUREF)
DEALLOCATE(ZPS  )
DEALLOCATE(ZSFTH)
DEALLOCATE(ZSFTQ)
!
! Local variables :
!
DEALLOCATE(ZZ0   )
DEALLOCATE(ZQSAT )
DEALLOCATE(ZUSTAR)
DEALLOCATE(ZCD   )
DEALLOCATE(ZCDN  )
DEALLOCATE(ZCH   )
DEALLOCATE(ZRI   )
DEALLOCATE(ZRESA )
DEALLOCATE(ZZ0H  )
IF (LHOOK) CALL DR_HOOK('DEALLOC_AND_PACK_ICE',1,ZHOOK_HANDLE)
!
END SUBROUTINE DEALLOC_AND_PACK_ICE
!==========================================================================================
!
END SUBROUTINE COUPLING_ICEFLUX_n
