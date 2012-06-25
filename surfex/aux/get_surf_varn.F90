!     ##########################
      MODULE MODI_GET_SURF_VAR_n
!     ##########################
INTERFACE
      SUBROUTINE GET_SURF_VAR_n(HPROGRAM, KI, PSEA, PWATER, PNATURE, PTOWN,   &
                                 PT2M, PQ2M, PZ0, PZ0H, PZ0EFF,                &
                                 PZ0_SEA, PZ0_WATER, PZ0_NATURE, PZ0_TOWN,     &
                                 PZ0H_SEA, PZ0H_WATER, PZ0H_NATURE, PZ0H_TOWN, &
                                 PQS_SEA, PQS_WATER, PQS_NATURE, PQS_TOWN,     &
                                 PPSNG, PPSNV, PTWSNOW, PZS, PSSO_STDEV        )
!
CHARACTER(LEN=6),   INTENT(IN)            :: HPROGRAM    
INTEGER,            INTENT(IN)            :: KI         ! number of points
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PSEA       ! sea fraction
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PWATER     ! water fraction
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PNATURE    ! nature fraction
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PTOWN      ! town fraction
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PT2M       ! Air temperature at 2 meters         (K)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQ2M       ! Air humidity at 2 meters            (kg/kg)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0        ! surface roughness length            (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H       ! surface roughness length for heat   (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0EFF     ! effective roughness length for heat (m)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_SEA    ! surface roughness length over sea   (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_WATER  ! surface roughness length over water (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_NATURE ! surface roughness length over nature(m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_TOWN   ! surface roughness length over town  (m)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_SEA    ! surface roughness length for heat over sea   (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_WATER  ! surface roughness length for heat over water (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_NATURE ! surface roughness length for heat over nature(m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_TOWN   ! surface roughness length for heat over town  (m)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_SEA    ! surface humidity over sea           (kg/kg)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_WATER  ! surface humidity over water         (kg/kg)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_NATURE ! surface humidity over nature        (kg/kg)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_TOWN   ! surface humidity over town          (kg/kg)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PPSNG      ! snow fraction over ground           (-)        
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PPSNV      ! snow fraction over vegetation       (-)    
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZS        ! surface orography                   (m)    
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PTWSNOW    ! Snow total reservoir
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PSSO_STDEV ! S.S.O. standard deviation           (m)
!
!
END SUBROUTINE GET_SURF_VAR_n
!
END INTERFACE
END MODULE MODI_GET_SURF_VAR_n
!     #######################################################################
      SUBROUTINE GET_SURF_VAR_n(HPROGRAM, KI, PSEA, PWATER, PNATURE, PTOWN,  &
                                 PT2M, PQ2M, PZ0, PZ0H, PZ0EFF,               &
                                 PZ0_SEA, PZ0_WATER, PZ0_NATURE, PZ0_TOWN,    &
                                 PZ0H_SEA, PZ0H_WATER, PZ0H_NATURE, PZ0H_TOWN,&
                                 PQS_SEA, PQS_WATER, PQS_NATURE, PQS_TOWN,    &
                                 PPSNG, PPSNV, PTWSNOW, PZS, PSSO_STDEV )       
!     #######################################################################
!
!!****  *GET_SURF_VAR_n* - gets some surface fields on atmospheric grid
!!
!!    PURPOSE
!!    -------
!!
!!    This program returns some surface variables neede by the atmosphere
!!
!!**  METHOD
!!    ------
!!
!!    Several functions are called in order to initialize surface variables
!!    needed by the atmospheric model. These functions fill the required arrays by
!!    the diagnosed values computed during the run. Since all arrays are optional,
!!    this program may be called with any of the arguments described above.
!!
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
!!	P. Le Moigne   *Meteo France*	
!       S. Riette   06/2010 PSSO_STDEV and PTWSNOW added
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2006
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,     ONLY : XUNDEF
USE MODD_SURF_ATM_n,   ONLY : CWATER
USE MODI_GET_LUOUT
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),   INTENT(IN)            :: HPROGRAM    
INTEGER,            INTENT(IN)            :: KI         ! number of points
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PSEA       ! sea fraction
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PWATER     ! water fraction
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PNATURE    ! nature fraction
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PTOWN      ! town fraction
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PT2M       ! Air temperature at 2 meters         (K)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQ2M       ! Air humidity at 2 meters            (kg/kg)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0        ! surface roughness length            (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H       ! surface roughness length for heat   (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0EFF     ! effective roughness length for heat (m)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_SEA    ! surface roughness length over sea   (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_WATER  ! surface roughness length over water (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_NATURE ! surface roughness length over nature(m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0_TOWN   ! surface roughness length over town  (m)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_SEA    ! surface roughness length for heat over sea   (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_WATER  ! surface roughness length for heat over water (m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_NATURE ! surface roughness length for heat over nature(m)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0H_TOWN   ! surface roughness length for heat over town  (m)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_SEA    ! surface humidity over sea           (kg/kg)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_WATER  ! surface humidity over water         (kg/kg)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_NATURE ! surface humidity over nature        (kg/kg)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PQS_TOWN   ! surface humidity over town          (kg/kg)
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PPSNG      ! snow fraction over ground           (-)        
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PPSNV      ! snow fraction over vegetation       (-)
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PTWSNOW    ! Snow total reservoir
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZS        ! surface orography                   (m)    
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PSSO_STDEV ! S.S.O. standard deviation           (m)
!
!
!-------------------------------------------------------------------------------
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!  Arrays defined for all grid points
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZSEA    ! fraction of sea
REAL, DIMENSION(:),   ALLOCATABLE  :: ZWATER  ! fraction of water
REAL, DIMENSION(:),   ALLOCATABLE  :: ZNATURE ! fraction of nature
REAL, DIMENSION(:),   ALLOCATABLE  :: ZTOWN   ! fraction of town
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZRN     ! net radiation flux
REAL, DIMENSION(:),   ALLOCATABLE  :: ZH      ! sensible heat flux
REAL, DIMENSION(:),   ALLOCATABLE  :: ZLE     ! latent heat flux
REAL, DIMENSION(:),   ALLOCATABLE  :: ZGFLUX  ! ground flux
REAL, DIMENSION(:),   ALLOCATABLE  :: ZT2M    ! 2m temperature
REAL, DIMENSION(:),   ALLOCATABLE  :: ZQ2M    ! 2m specific humidity
REAL, DIMENSION(:),   ALLOCATABLE  :: ZHU2M   ! 2m relative humidity
REAL, DIMENSION(:),   ALLOCATABLE  :: ZZON10M ! 10m zonal wind
REAL, DIMENSION(:),   ALLOCATABLE  :: ZMER10M ! 10m meridian wind
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZZ0     ! roughness length for momentum
REAL, DIMENSION(:),   ALLOCATABLE  :: ZZ0H    ! roughness length for heat
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZPSNG 
REAL, DIMENSION(:),   ALLOCATABLE  :: ZPSNV 
REAL, DIMENSION(:),   ALLOCATABLE  :: ZTWSNOW ! Snow total reservoir
REAL, DIMENSION(:),   ALLOCATABLE  :: ZSSO_STDEV
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZZS 
!
!  Arrays defined for each tile
!
INTEGER :: KI_SEA    ! dimension of sea tile
INTEGER :: KI_WATER  ! dimension of water tile
INTEGER :: KI_NATURE ! dimension of nature tile
INTEGER :: KI_TOWN   ! dimension of town tile
!
INTEGER, DIMENSION(:), ALLOCATABLE :: KMASK_SEA    ! sea mask
INTEGER, DIMENSION(:), ALLOCATABLE :: KMASK_WATER  ! water mask
INTEGER, DIMENSION(:), ALLOCATABLE :: KMASK_NATURE ! nature mask
INTEGER, DIMENSION(:), ALLOCATABLE :: KMASK_TOWN   ! town mask
!
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0_SEA    ! surface roughness length over sea   (m)
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0_WATER  ! surface roughness length over water (m)
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0_NATURE ! surface roughness length over nature(m)
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0_TOWN   ! surface roughness length over town  (m)
!
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0H_SEA    ! surface roughness length for heat over sea   (m)
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0H_WATER  ! surface roughness length for heat over water (m)
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0H_NATURE ! surface roughness length for heat over nature(m)
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0H_TOWN   ! surface roughness length for heat over town  (m)
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZQS_SEA      ! surface humidity over sea
REAL, DIMENSION(:),   ALLOCATABLE  :: ZQS_WATER    ! surface humidity over water
REAL, DIMENSION(:),   ALLOCATABLE  :: ZQS_NATURE   ! surface humidity over nature
REAL, DIMENSION(:),   ALLOCATABLE  :: ZQS_TOWN     ! surface humidity over town
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZZ0EFF  ! effective roughness length (z0v+z0rel)
!
INTEGER                            :: JI           ! loop index over tiles
INTEGER                            :: ILUOUT       ! unit number
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!*   0. Logical unit for writing out
!
IF (LHOOK) CALL DR_HOOK('MODI_GET_SURF_VAR_N:GET_SURF_VAR_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!*   1. Fraction of each tile
!
IF (PRESENT(PSEA) .OR. PRESENT(PWATER) .OR. PRESENT(PNATURE) .OR. PRESENT(PTOWN)) THEN
   !
   ALLOCATE( ZSEA    ( KI ))
   ALLOCATE( ZWATER  ( KI ))
   ALLOCATE( ZNATURE ( KI ))
   ALLOCATE( ZTOWN   ( KI ))
   !
   CALL GET_FRAC_n(HPROGRAM, KI, ZSEA, ZWATER, ZNATURE, ZTOWN)
   !
   IF (PRESENT(PSEA)   ) PSEA    = ZSEA
   IF (PRESENT(PWATER) ) PWATER  = ZWATER
   IF (PRESENT(PNATURE)) PNATURE = ZNATURE
   IF (PRESENT(PTOWN)  ) PTOWN   = ZTOWN
   !
   DEALLOCATE( ZSEA    )
   DEALLOCATE( ZWATER  )
   DEALLOCATE( ZNATURE )
   DEALLOCATE( ZTOWN   )
   !
END IF
!
!-------------------------------------------------------------------------------
!
!*   2. Parameters at 2 meters
!
IF ( PRESENT(PT2M) .OR. PRESENT(PQ2M) ) THEN
   !
   ALLOCATE( ZRN    ( KI ))
   ALLOCATE( ZH     ( KI ))
   ALLOCATE( ZLE    ( KI ))
   ALLOCATE( ZGFLUX ( KI ))
   ALLOCATE( ZT2M   ( KI ))
   ALLOCATE( ZQ2M   ( KI ))
   ALLOCATE( ZHU2M  ( KI ))
   ALLOCATE( ZZON10M( KI ))
   ALLOCATE( ZMER10M( KI ))
   !
   CALL GET_FLUX_n(HPROGRAM, KI, ZRN, ZH, ZLE, ZGFLUX, ZT2M, ZQ2M, ZHU2M, ZZON10M, ZMER10M)
   !
   IF (PRESENT(PT2M)   ) PT2M    = ZT2M
   IF (PRESENT(PQ2M)   ) PQ2M    = ZQ2M
   !
   DEALLOCATE( ZRN     )
   DEALLOCATE( ZH      )
   DEALLOCATE( ZLE     )
   DEALLOCATE( ZGFLUX  )
   DEALLOCATE( ZT2M    )
   DEALLOCATE( ZQ2M    )
   DEALLOCATE( ZHU2M   )
   DEALLOCATE( ZZON10M )
   DEALLOCATE( ZMER10M )
   !
END IF
!
!-------------------------------------------------------------------------------
!
!*   3. Roughness lengths
!
IF ( PRESENT(PZ0) .OR. PRESENT(PZ0H) ) THEN
   !
   ALLOCATE( ZZ0    ( KI ))
   ALLOCATE( ZZ0H   ( KI ))
   !
   CALL GET_Z0_n(HPROGRAM, KI, ZZ0, ZZ0H)
   !
   IF (PRESENT(PZ0)    ) PZ0    = ZZ0
   IF (PRESENT(PZ0H)   ) PZ0H   = ZZ0H
   !
   DEALLOCATE( ZZ0     )
   DEALLOCATE( ZZ0H    )
   !
END IF
!
!-------------------------------------------------------------------------------
!
!*   4. Surface humidity for each tile (qs is not aggregated)
!
IF ( PRESENT(PQS_SEA) .OR. PRESENT(PZ0_SEA) .OR. PRESENT(PZ0H_SEA) ) THEN
   !
   ! Get parameters over sea tile
   !
   IF ( .NOT.PRESENT(PSEA) ) THEN
      !
      CALL ABOR1_SFX('GET_SURF_VARN: ARGUMENT PSEA MISSING')
      !
   ENDIF
   !
   KI_SEA  = COUNT(PSEA    (:) > 0.0)
   !
   ALLOCATE( KMASK_SEA  ( KI_SEA    ))
   ALLOCATE( ZQS_SEA    ( KI_SEA    ))
   ALLOCATE( ZZ0_SEA    ( KI_SEA    ))
   ALLOCATE( ZZ0H_SEA   ( KI_SEA    ))
   !
   CALL GET_1D_MASK(KI_SEA,   KI, PSEA,    KMASK_SEA   )
   !
   CALL GET_VAR_SEA_n(HPROGRAM, KI_SEA, ZQS_SEA, ZZ0_SEA, ZZ0H_SEA)
   !
   IF(PRESENT(PQS_SEA))THEN
      PQS_SEA    (:) = XUNDEF
      DO JI = 1, KI_SEA
         PQS_SEA(KMASK_SEA(JI))  = ZQS_SEA(JI)
      END DO
   ENDIF
   !   
   IF(PRESENT(PZ0_SEA))THEN
      PZ0_SEA    (:) = XUNDEF
      DO JI = 1, KI_SEA
         PZ0_SEA(KMASK_SEA(JI))  = ZZ0_SEA(JI)
      END DO
   ENDIF
   !
   IF(PRESENT(PZ0H_SEA))THEN
      PZ0H_SEA   (:) = XUNDEF
      DO JI = 1, KI_SEA
         PZ0H_SEA(KMASK_SEA(JI)) = ZZ0H_SEA(JI)
      END DO
   ENDIF
   !  
   DEALLOCATE( ZQS_SEA      )
   DEALLOCATE( ZZ0_SEA      )
   DEALLOCATE( ZZ0H_SEA     )
   DEALLOCATE( KMASK_SEA    )
   !
ENDIF
   !
   !-------------------------------------------------------------------------------
   !
IF ( PRESENT(PQS_WATER) .OR. PRESENT(PZ0_WATER) .OR. PRESENT(PZ0H_WATER) ) THEN
   !
   ! Get parameters over water tile
   !
   IF ( .NOT.PRESENT(PWATER) ) THEN
      CALL ABOR1_SFX('GET_SURF_VARN: ARGUMENT PWATER MISSING')
   ENDIF
   !
   KI_WATER  = COUNT(PWATER  (:) > 0.0)
   !
   ALLOCATE( KMASK_WATER ( KI_WATER  ))
   ALLOCATE( ZQS_WATER   ( KI_WATER  ))
   ALLOCATE( ZZ0_WATER   ( KI_WATER  ))
   ALLOCATE( ZZ0H_WATER  ( KI_WATER  ))
   !
   CALL GET_1D_MASK(KI_WATER, KI, PWATER,  KMASK_WATER )
   !
   CALL GET_VAR_WATER_n(HPROGRAM, KI_WATER, CWATER, ZQS_WATER, ZZ0_WATER, ZZ0H_WATER)
   !
   IF(PRESENT(PQS_WATER))THEN
      PQS_WATER    (:) = XUNDEF
      DO JI = 1, KI_WATER
         PQS_WATER(KMASK_WATER(JI))  = ZQS_WATER(JI)
      END DO
   ENDIF
   !   
   IF(PRESENT(PZ0_WATER))THEN
      PZ0_WATER    (:) = XUNDEF
      DO JI = 1, KI_WATER
         PZ0_WATER(KMASK_WATER(JI))  = ZZ0_WATER(JI)
      END DO
   ENDIF
   !
   IF(PRESENT(PZ0H_WATER))THEN
      PZ0H_WATER   (:) = XUNDEF
      DO JI = 1, KI_WATER
         PZ0H_WATER(KMASK_WATER(JI)) = ZZ0H_WATER(JI)
      END DO
   ENDIF
   !  
   DEALLOCATE( ZQS_WATER   )
   DEALLOCATE( ZZ0_WATER   )
   DEALLOCATE( ZZ0H_WATER  )
   DEALLOCATE( KMASK_WATER )
   !
ENDIF
   !
   !-------------------------------------------------------------------------------
   !
IF ( PRESENT(PQS_NATURE) .OR. PRESENT(PPSNG) .OR. PRESENT(PPSNV) .OR.  PRESENT(PZ0EFF).OR. &
   & PRESENT(PTWSNOW)) THEN
   !
   ! Get parameters over nature tile
   !
   !
   IF ( .NOT.PRESENT(PNATURE) ) THEN
      !
      CALL ABOR1_SFX('GET_SURF_VARN: ARGUMENT PNATURE MISSING')
      !
   ENDIF
   !   
   KI_NATURE = COUNT(PNATURE (:) > 0.0)
   !
   ALLOCATE( KMASK_NATURE( KI_NATURE ))
   ALLOCATE( ZQS_NATURE  ( KI_NATURE ))
   ALLOCATE( ZZ0_NATURE  ( KI_NATURE ))
   ALLOCATE( ZZ0H_NATURE ( KI_NATURE ))
   ALLOCATE( ZPSNG       ( KI_NATURE ))
   ALLOCATE( ZPSNV       ( KI_NATURE ))
   ALLOCATE( ZZ0EFF      ( KI_NATURE ))
   ALLOCATE( ZTWSNOW     ( KI_NATURE ))
   !
   CALL GET_1D_MASK(KI_NATURE,KI, PNATURE, KMASK_NATURE)
   !
   CALL GET_VAR_NATURE_n(HPROGRAM, KI_NATURE, ZQS_NATURE, ZPSNG, ZPSNV, &
    & ZZ0EFF, ZZ0_NATURE,ZZ0H_NATURE, ZTWSNOW)
   !
   IF(PRESENT(PQS_NATURE))THEN
      PQS_NATURE    (:) = XUNDEF
      DO JI = 1, KI_NATURE
         PQS_NATURE(KMASK_NATURE(JI))  = ZQS_NATURE(JI)
      END DO
   ENDIF
   !   
   IF(PRESENT(PZ0_NATURE))THEN
      PZ0_NATURE    (:) = XUNDEF
      DO JI = 1, KI_NATURE
         PZ0_NATURE(KMASK_NATURE(JI))  = ZZ0_NATURE(JI)
      END DO
   ENDIF
   !
   IF(PRESENT(PZ0H_NATURE))THEN
      PZ0H_NATURE   (:) = XUNDEF
      DO JI = 1, KI_NATURE
         PZ0H_NATURE(KMASK_NATURE(JI)) = ZZ0H_NATURE(JI)
      END DO
   ENDIF
   !  

   DEALLOCATE( ZQS_NATURE    )
   DEALLOCATE( ZZ0_NATURE    )
   DEALLOCATE( ZZ0H_NATURE   )
   !
   IF ( PRESENT(PPSNG) ) THEN
   !
      PPSNG      (:) = XUNDEF
      DO JI = 1, KI_NATURE
         PPSNG     (KMASK_NATURE(JI)) = ZPSNG     (JI)
      END DO
   !
   ENDIF
   !
   IF ( PRESENT(PPSNV) ) THEN
   !
      PPSNV      (:) = XUNDEF
      DO JI = 1, KI_NATURE
         PPSNV     (KMASK_NATURE(JI)) = ZPSNV     (JI)
      END DO
   !
   ENDIF
   !
   IF(PRESENT(PTWSNOW)) THEN
      PTWSNOW(:)=XUNDEF
      DO JI = 1, KI_NATURE
         PTWSNOW(KMASK_NATURE(JI))=ZTWSNOW(JI)
      ENDDO
   ENDIF
   DEALLOCATE( ZPSNG         )
   DEALLOCATE( ZPSNV         )
   DEALLOCATE( ZTWSNOW       )
   !
   IF ( PRESENT(PZ0EFF) ) THEN
   !
      PZ0EFF     (:) = XUNDEF
      DO JI = 1, KI_NATURE
         PZ0EFF    (KMASK_NATURE(JI)) = ZZ0EFF    (JI)
      END DO
   !
   ENDIF
   !
   DEALLOCATE( ZZ0EFF        )
   DEALLOCATE( KMASK_NATURE  )
   !
ENDIF
   !
   !-------------------------------------------------------------------------------
   !
IF ( PRESENT(PQS_TOWN) .OR. PRESENT(PZ0_TOWN) .OR. PRESENT(PZ0H_TOWN) ) THEN
   !
   ! Get parameters over town tile
   !
   PQS_TOWN   (:) = XUNDEF
   PZ0_TOWN   (:) = XUNDEF
   PZ0H_TOWN  (:) = XUNDEF
   !
   IF ( .NOT.PRESENT(PTOWN) ) THEN
      !
      CALL ABOR1_SFX('GET_SURF_VARN: ARGUMENT PTOWN MISSING')
      !
   ENDIF
   !
   KI_TOWN   = COUNT(PTOWN   (:) > 0.0)
   !
   ALLOCATE( KMASK_TOWN ( KI_TOWN   ))
   ALLOCATE( ZQS_TOWN   ( KI_TOWN   ))
   ALLOCATE( ZZ0_TOWN   ( KI_TOWN   ))
   ALLOCATE( ZZ0H_TOWN  ( KI_TOWN   ))
   !
   CALL GET_1D_MASK(KI_TOWN,  KI, PTOWN,   KMASK_TOWN  )
   !
   CALL GET_VAR_TOWN_n(HPROGRAM, KI_TOWN, ZQS_TOWN, ZZ0_TOWN, ZZ0H_TOWN)
   !
   IF(PRESENT(PQS_TOWN))THEN
      PQS_TOWN    (:) = XUNDEF
      DO JI = 1, KI_TOWN
         PQS_TOWN(KMASK_TOWN(JI))  = ZQS_TOWN(JI)
      END DO
   ENDIF
   !   
   IF(PRESENT(PZ0_TOWN))THEN
      PZ0_TOWN    (:) = XUNDEF
      DO JI = 1, KI_TOWN
         PZ0_TOWN(KMASK_TOWN(JI))  = ZZ0_TOWN(JI)
      END DO
   ENDIF
   !
   IF(PRESENT(PZ0H_TOWN))THEN
      PZ0H_TOWN   (:) = XUNDEF
      DO JI = 1, KI_TOWN
         PZ0H_TOWN(KMASK_TOWN(JI)) = ZZ0H_TOWN(JI)
      END DO
   ENDIF
   !  
   DEALLOCATE( ZQS_TOWN   )
   DEALLOCATE( ZZ0_TOWN   )
   DEALLOCATE( ZZ0H_TOWN  )
   DEALLOCATE( KMASK_TOWN )
   !
END IF
!
!*   5. Orography
!
IF (PRESENT(PZS)) THEN
   !
   ALLOCATE( ZZS     ( KI ))
   !
   CALL GET_ZS_n(HPROGRAM, KI, ZZS)
   !
   IF (PRESENT(PZS)    ) PZS     = ZZS
   !
   DEALLOCATE( ZZS     )
   !
END IF
!
!*   6. SSO STDEV
!
IF (PRESENT(PSSO_STDEV)) THEN
   !
   ALLOCATE( ZSSO_STDEV( KI ))
   !
   CALL GET_SSO_STDEV_n('ASCII ', KI, ZSSO_STDEV)
   !
   IF (PRESENT(PSSO_STDEV)    ) PSSO_STDEV     = ZSSO_STDEV
   !
   DEALLOCATE( ZSSO_STDEV     )
   !
END IF
IF (LHOOK) CALL DR_HOOK('MODI_GET_SURF_VAR_N:GET_SURF_VAR_N',1,ZHOOK_HANDLE)
!
!==============================================================================
!
END SUBROUTINE GET_SURF_VAR_n
