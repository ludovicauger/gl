!     ########################
      MODULE MODI_PUT_SFXCPL_n
!     ########################
INTERFACE
SUBROUTINE PUT_SFXCPL_n(HPROGRAM,KI,KSW,PZENITH,PSW_BANDS,PTSRAD,     &
                         PEMIS,PDIR_ALB,PSCA_ALB,PICE,PSST,PALB_SEAICE,&
                         PUMER,PVMER,PTICE) 
!
CHARACTER(LEN=6),        INTENT(IN)  :: HPROGRAM
INTEGER,                 INTENT(IN)  :: KI      ! number of points
INTEGER,                 INTENT(IN)  :: KSW     ! number of bands
!
REAL, DIMENSION(KI),      INTENT(IN) :: PZENITH
REAL, DIMENSION(KSW),     INTENT(IN) :: PSW_BANDS ! mean wavelength of each shortwave band (m)
!
REAL, DIMENSION(KI),     INTENT(OUT) :: PTSRAD   ! Total radiative temperature see by the atmosphere
REAL, DIMENSION(KI),     INTENT(OUT) :: PEMIS    ! Total emissivity see by the atmosphere
REAL, DIMENSION(KI,KSW), INTENT(OUT) :: PDIR_ALB ! Total direct albedo see by the atmosphere
REAL, DIMENSION(KI,KSW), INTENT(OUT) :: PSCA_ALB ! Total diffus albedo see by the atmosphere
!
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PICE        ! Sea/Ice fraction
REAL, DIMENSION(KI),     INTENT(INOUT), OPTIONAL :: PSST        ! SST
REAL, DIMENSION(KI),     INTENT(INOUT), OPTIONAL :: PALB_SEAICE ! Sea_ice albedo
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PUMER       ! U sea current
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PVMER       ! V sea current
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PTICE       ! Sea ice temperature
!
END SUBROUTINE PUT_SFXCPL_n
!
END INTERFACE
END MODULE MODI_PUT_SFXCPL_n
!     #################################################################################################
      SUBROUTINE PUT_SFXCPL_n(HPROGRAM,KI,KSW,PZENITH,PSW_BANDS,PTSRAD,     &
                               PEMIS,PDIR_ALB,PSCA_ALB,PICE,PSST,PALB_SEAICE,&
                               PUMER,PVMER,PTICE) 
!     #################################################################################################
!
!!****  *PUT_SFXCPL_n* - routine to modify some variables in surfex from information coming
!                        from an ocean and/or a river routing model (but already on Surfex grid)
!                        Direct and diffuse total albedo are initialysed to GELATO sea-ice albedo
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	B. Decharme      *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    08/2009
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_CSTS,       ONLY : XTT, XTTS, XICEC
!
USE MODD_SEAFLUX_n,  ONLY : XUMER, XVMER
!                            
USE MODI_PACK_SAME_RANK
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
CHARACTER(LEN=6),        INTENT(IN)  :: HPROGRAM
INTEGER,                 INTENT(IN)  :: KI      ! number of points
INTEGER,                 INTENT(IN)  :: KSW     ! number of bands
!
REAL, DIMENSION(KI),      INTENT(IN) :: PZENITH
REAL, DIMENSION(KSW),     INTENT(IN) :: PSW_BANDS ! mean wavelength of each shortwave band (m)
!
REAL, DIMENSION(KI),     INTENT(OUT) :: PTSRAD   ! Total radiative temperature see by the atmosphere
REAL, DIMENSION(KI),     INTENT(OUT) :: PEMIS    ! Total emissivity see by the atmosphere
REAL, DIMENSION(KI,KSW), INTENT(OUT) :: PDIR_ALB ! Total direct albedo see by the atmosphere
REAL, DIMENSION(KI,KSW), INTENT(OUT) :: PSCA_ALB ! Total diffus albedo see by the atmosphere
!
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PICE        ! Sea/Ice fraction
REAL, DIMENSION(KI),     INTENT(INOUT), OPTIONAL :: PSST        ! SST
REAL, DIMENSION(KI),     INTENT(INOUT), OPTIONAL :: PALB_SEAICE ! Sea_ice albedo
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PUMER       ! U sea current
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PVMER       ! V sea current
REAL, DIMENSION(KI),     INTENT(IN   ), OPTIONAL :: PTICE       ! Sea ice temperature
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZSEA    ! fraction of sea
REAL, DIMENSION(:),   ALLOCATABLE  :: ZWATER  ! fraction of water
REAL, DIMENSION(:),   ALLOCATABLE  :: ZNATURE ! fraction of nature
REAL, DIMENSION(:),   ALLOCATABLE  :: ZTOWN   ! fraction of town
!
REAL, DIMENSION(:),   ALLOCATABLE  :: ZICE     ! ice fraction from GELATO
REAL, DIMENSION(:),   ALLOCATABLE  :: ZTS      ! total SST (+ice)
REAL, DIMENSION(:),   ALLOCATABLE  :: ZTICE    ! Sea-ice temperature
REAL, DIMENSION(:),   ALLOCATABLE  :: ZDIR_ALB ! Initialization of total direct albedo
REAL, DIMENSION(:),   ALLOCATABLE  :: ZSCA_ALB ! Initialization of total direct albedo
REAL, DIMENSION(:),   ALLOCATABLE  :: ZICE_ALB ! Sea-ice albedo (from GELATO)
!
INTEGER, DIMENSION(:), ALLOCATABLE :: IMASK   ! Working mask
!
REAL    :: ZMIN, ZMAX
INTEGER :: ILU, ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_PUT_SFXCPL_N:PUT_SFXCPL_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!-------------------------------------------------------------------------------
!
! Global argument
!
ALLOCATE(ZSEA   ( KI ))
ALLOCATE(ZWATER ( KI ))
ALLOCATE(ZNATURE( KI ))
ALLOCATE(ZTOWN  ( KI ))
!
CALL GET_FRAC_n(HPROGRAM, KI, ZSEA, ZWATER, ZNATURE, ZTOWN)
!
!-------------------------------------------------------------------------------
! Put variable over sea tile
!
IF(PRESENT(PICE).AND.PRESENT(PSST).AND.PRESENT(PTICE).AND.PRESENT(PALB_SEAICE).AND.PRESENT(PUMER).AND.PRESENT(PVMER))THEN
!
  ILU=COUNT(ZSEA(:)>0.0)
!  
  IF(ILU>0)THEN
!
    ALLOCATE(IMASK(ILU))
    CALL GET_1D_MASK(ILU,KI,ZSEA,IMASK)
!
    ALLOCATE(ZICE    (ILU))
    ALLOCATE(ZTS     (ILU))
    ALLOCATE(ZTICE   (ILU))
    ALLOCATE(ZDIR_ALB(ILU))
    ALLOCATE(ZSCA_ALB(ILU))
    ALLOCATE(ZICE_ALB(ILU))
!
    CALL PACK_SAME_RANK(IMASK,PICE       (:),ZICE    (:))
    CALL PACK_SAME_RANK(IMASK,PSST       (:),ZTS     (:))
    CALL PACK_SAME_RANK(IMASK,PTICE      (:),ZTICE   (:))
    CALL PACK_SAME_RANK(IMASK,PALB_SEAICE(:),ZDIR_ALB(:))
    CALL PACK_SAME_RANK(IMASK,PALB_SEAICE(:),ZSCA_ALB(:))
    CALL PACK_SAME_RANK(IMASK,PALB_SEAICE(:),ZICE_ALB(:))
!
    ZMIN=MINVAL(ZTS(:))
    ZMAX=MAXVAL(ZTS(:))
    IF(ZMIN<=0.0.OR.ZMAX>500.)THEN
      WRITE(ILUOUT,*)'!'
      WRITE(ILUOUT,*)'PUT_SFXCPL_n: SST not define over at least one point'
      WRITE(ILUOUT,*)'              MIN SST =',ZMIN,'MAX SST =',ZMAX
      WRITE(ILUOUT,*)'              There is certainly a problem between  '
      WRITE(ILUOUT,*)'              SURFEX and OASIS sea/land mask        '
      CALL ABOR1_SFX('PUT_SFXCPL_n: Abort -> SST not define               ')
      WRITE(ILUOUT,*)'!'
    ENDIF
!
    WHERE(ZICE(:)>=XICEC)
          ZTS (:) = MIN(ZTS(:),XTTS-0.01)
    ELSEWHERE
          ZTS (:) = MAX(ZTS(:), XTTS)
    ENDWHERE
!
    CALL PUT_RAD_SEA_n(HPROGRAM,ILU,ZTS,ZTICE,ZDIR_ALB,ZSCA_ALB,ZICE_ALB)
!
    CALL PACK_SAME_RANK(IMASK,PUMER(:),XUMER(:))
    CALL PACK_SAME_RANK(IMASK,PVMER(:),XVMER(:))
!
    DEALLOCATE(IMASK   )
    DEALLOCATE(ZICE    )
    DEALLOCATE(ZTS     )
    DEALLOCATE(ZTICE   )
    DEALLOCATE(ZDIR_ALB)
    DEALLOCATE(ZSCA_ALB)
    DEALLOCATE(ZICE_ALB)
!
  ENDIF
!
ENDIF
!
!-------------------------------------------------------------------------------
! Put variable over water tile
!
IF(PRESENT(PICE).AND.PRESENT(PSST).AND.PRESENT(PTICE).AND.PRESENT(PALB_SEAICE))THEN
!
  ILU=COUNT(ZWATER(:)>0.0)
!  
  IF(ILU>0)THEN
!          
    ALLOCATE(IMASK(ILU))
    CALL GET_1D_MASK(ILU,KI,ZWATER,IMASK)
!
    ALLOCATE(ZICE    (ILU))
    ALLOCATE(ZTS     (ILU))
    ALLOCATE(ZTICE   (ILU))
    ALLOCATE(ZDIR_ALB(ILU))
    ALLOCATE(ZSCA_ALB(ILU))
    ALLOCATE(ZICE_ALB(ILU))
!
    CALL PACK_SAME_RANK(IMASK,PICE       (:),ZICE    (:))
    CALL PACK_SAME_RANK(IMASK,PSST       (:),ZTS     (:))
    CALL PACK_SAME_RANK(IMASK,PTICE      (:),ZTICE   (:))
    CALL PACK_SAME_RANK(IMASK,PALB_SEAICE(:),ZDIR_ALB(:))
    CALL PACK_SAME_RANK(IMASK,PALB_SEAICE(:),ZSCA_ALB(:))
    CALL PACK_SAME_RANK(IMASK,PALB_SEAICE(:),ZICE_ALB(:))
!
    ZMIN=MINVAL(ZTS(:))
    ZMAX=MAXVAL(ZTS(:))
    IF(ZMIN<=0.0.OR.ZMAX>500.)THEN
      WRITE(ILUOUT,*)'!'
      WRITE(ILUOUT,*)'PUT_SFXCPL_n: TS not define over at least one point'
      WRITE(ILUOUT,*)'              MIN TS =',ZMIN,'MAX TS =',ZMAX
      WRITE(ILUOUT,*)'              There is certainly a problem between  '
      WRITE(ILUOUT,*)'              SURFEX and OASIS sea/land mask        '
      CALL ABOR1_SFX('PUT_SFXCPL_n: Abort -> TS WATER not define          ')
      WRITE(ILUOUT,*)'!'
    ENDIF
!
    WHERE(ZICE(:)>=XICEC)
          ZTS (:) = MIN(ZTS(:),XTT-0.01)
    ELSEWHERE
          ZTS (:) = MAX(ZTS(:), XTT)
    ENDWHERE
!
    CALL PUT_RAD_WAT_n(HPROGRAM,ILU,ZTS,ZTICE,ZDIR_ALB,ZSCA_ALB,ZICE_ALB)
!
    DEALLOCATE(IMASK   )
    DEALLOCATE(ZICE    )
    DEALLOCATE(ZTS     )
    DEALLOCATE(ZTICE   )
    DEALLOCATE(ZDIR_ALB)
    DEALLOCATE(ZSCA_ALB)
    DEALLOCATE(ZICE_ALB)
!
  ENDIF
!  
ENDIF
!
!-------------------------------------------------------------------------------
! Update radiative properties at time t+1 for radiative scheme
!-------------------------------------------------------------------------------
!
CALL UPDATE_ESM_SURF_ATM_n(HPROGRAM,KI,KSW,PZENITH,PSW_BANDS,PTSRAD,PDIR_ALB,PSCA_ALB,PEMIS)
!
!-------------------------------------------------------------------------------
!
DEALLOCATE(ZSEA   )
DEALLOCATE(ZWATER )
DEALLOCATE(ZNATURE)
DEALLOCATE(ZTOWN  )
IF (LHOOK) CALL DR_HOOK('MODI_PUT_SFXCPL_N:PUT_SFXCPL_N',1,ZHOOK_HANDLE)
!
!==============================================================================
!
END SUBROUTINE PUT_SFXCPL_n

