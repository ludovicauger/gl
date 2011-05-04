!   ################################
    MODULE MODI_PREP_HOR_SNOW_FIELDS
!   ################################
!
INTERFACE
!
SUBROUTINE PREP_HOR_SNOW_FIELDS(HPROGRAM,HSURF,              &
                                 HFILE,HFILETYPE,KLUOUT,OUNIF,&
                                 KPATCH,                      &
                                 KL,TPSNOW,                   &
                                 PUNIF_WSNOW, PUNIF_RSNOW,    &
                                 PUNIF_TSNOW, PUNIF_ASNOW,    &
                                 PPATCH                       ) 
!
USE MODD_TYPE_SNOW
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! file type
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
LOGICAL,            INTENT(IN)  :: OUNIF     ! flag for prescribed uniform field
INTEGER,            INTENT(IN)  :: KPATCH    ! patch number for output scheme
INTEGER,            INTENT(IN)  :: KL        ! number of points
TYPE(SURF_SNOW)                 :: TPSNOW    ! snow fields
REAL,               INTENT(IN)  :: PUNIF_WSNOW ! prescribed snow content (kg/m2)
REAL,               INTENT(IN)  :: PUNIF_RSNOW ! prescribed density (kg/m3)
REAL,               INTENT(IN)  :: PUNIF_TSNOW ! prescribed temperature (K)
REAL,               INTENT(IN)  :: PUNIF_ASNOW ! prescribed albedo (-)
REAL,DIMENSION(:,:),INTENT(IN), OPTIONAL  :: PPATCH ! fraction of each patch
!
END SUBROUTINE PREP_HOR_SNOW_FIELDS
!
END INTERFACE
!
!
END MODULE MODI_PREP_HOR_SNOW_FIELDS
!     #######################################################
SUBROUTINE PREP_HOR_SNOW_FIELDS(HPROGRAM,HSURF,              &
                                 HFILE,HFILETYPE,KLUOUT,OUNIF,&
                                 KPATCH,                      &
                                 KL,TPSNOW,                   &
                                 PUNIF_WSNOW, PUNIF_RSNOW,    &
                                 PUNIF_TSNOW, PUNIF_ASNOW,    &
                                 PPATCH                       ) 
!     #######################################################
!
!
!!****  *PREP_HOR_SNOW_FIELDS* - prepares all snow fields for one surface scheme.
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
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!
!
USE MODD_TYPE_SNOW
!
USE MODD_SURF_PAR,       ONLY : XUNDEF

!
USE MODI_ALLOCATE_GR_SNOW
USE MODI_PREP_HOR_SNOW_FIELD
USE MODE_SNOW3L
USE MODI_GET_GRID_COORD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! file type
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
LOGICAL,            INTENT(IN)  :: OUNIF     ! flag for prescribed uniform field
INTEGER,            INTENT(IN)  :: KPATCH    ! patch number for output scheme
INTEGER,            INTENT(IN)  :: KL        ! number of points
TYPE(SURF_SNOW)                 :: TPSNOW    ! snow fields
REAL,               INTENT(IN)  :: PUNIF_WSNOW ! prescribed snow content (kg/m2)
REAL,               INTENT(IN)  :: PUNIF_RSNOW ! prescribed density (kg/m3)
REAL,               INTENT(IN)  :: PUNIF_TSNOW ! prescribed temperature (K)
REAL,               INTENT(IN)  :: PUNIF_ASNOW ! prescribed albedo (-)
REAL,DIMENSION(:,:),INTENT(IN), OPTIONAL  :: PPATCH ! fraction of each patch
!
!
!*      0.2    declarations of local variables
!
CHARACTER(LEN=8)                    :: YSNSURF   ! type of field
REAL,ALLOCATABLE,DIMENSION(:,:)     :: ZW        ! total snow content
REAL,ALLOCATABLE,DIMENSION(:,:)     :: ZWRHO     ! total snow content from rho profile alone
REAL,ALLOCATABLE,DIMENSION(:,:)     :: ZD        ! total snow depth
REAL,ALLOCATABLE,DIMENSION(:,:,:)   :: ZDEPTH    ! snow depth of each layer
REAL,DIMENSION(KL,KPATCH)           :: ZPATCH    ! fraction of each patch
!
INTEGER                             :: JPATCH    ! loop counter on patches
INTEGER                             :: JLAYER    ! loop counter on layers
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_SNOW_FIELDS:PREP_HOR_SNOW_FIELDS',0,ZHOOK_HANDLE)
IF (PRESENT(PPATCH)) THEN
   ZPATCH = PPATCH
ELSE
   ZPATCH = 1.
ENDIF
!
!*      1.     Allocation of output field
!
CALL ALLOCATE_GR_SNOW(TPSNOW,KL,KPATCH)
!
!---------------------------------------------------------------------------
!
!*      3.     Treatment of total snow content (kg/m2)
!
ALLOCATE(ZW(KL,KPATCH))
!
YSNSURF='W'//HSURF
CALL PREP_HOR_SNOW_FIELD(HPROGRAM,HFILE,HFILETYPE,KLUOUT,OUNIF,       &
                          YSNSURF,KPATCH,KL,TPSNOW,                    &
                          PUNIF_WSNOW, PUNIF_RSNOW,                    &
                          PUNIF_TSNOW, PUNIF_ASNOW,                    &
                          PF=ZW,PPATCH=ZPATCH                          ) 
!
!
!----------------------------------------------------------------------------
!
!*      4.     Treatment of total snow depth
!
ALLOCATE(ZD(KL,KPATCH))
!
YSNSURF='D'//HSURF
CALL PREP_HOR_SNOW_FIELD(HPROGRAM,HFILE,HFILETYPE,KLUOUT,OUNIF,       &
                          YSNSURF,KPATCH,KL,TPSNOW,                    &
                          PUNIF_WSNOW, PUNIF_RSNOW,                    &
                          PUNIF_TSNOW, PUNIF_ASNOW,                    &
                          PF=ZD,PPATCH=ZPATCH                          ) 
!
!* snow layer thickness definition
!
ALLOCATE(ZDEPTH(SIZE(TPSNOW%WSNOW,1),TPSNOW%NLAYER,KPATCH))
IF (TPSNOW%NLAYER==1) THEN
  DO JPATCH=1,KPATCH
    ZDEPTH(:,1,JPATCH) = ZD(:,JPATCH)
  END DO
ELSE IF (TPSNOW%SCHEME=='3-L' .OR. TPSNOW%SCHEME=='CRO') THEN
  DO JPATCH=1,KPATCH
    CALL SNOW3LGRID(ZDEPTH(:,:,JPATCH),ZD(:,JPATCH))
  END DO
END IF
!
!----------------------------------------------------------------------------
!
!*      4.     Snow density profile
!              --------------------
!

!* density profile
YSNSURF='R'//HSURF
CALL PREP_HOR_SNOW_FIELD(HPROGRAM,HFILE,HFILETYPE,KLUOUT,OUNIF,       &
                          YSNSURF,KPATCH,KL,TPSNOW,                    &
                          PUNIF_WSNOW, PUNIF_RSNOW,                    &
                          PUNIF_TSNOW, PUNIF_ASNOW,                    &
                          PDEPTH=ZDEPTH,PPATCH=ZPATCH                  ) 
!
!----------------------------------------------------------------------------
!
!*      5.     Snow water content profile
!              --------------------------
!
ALLOCATE(ZWRHO(SIZE(TPSNOW%WSNOW,1),KPATCH))
ZWRHO(:,:) = 0.
!
!* snow depth estimated from rho profile
DO JPATCH=1,KPATCH
  DO JLAYER=1,TPSNOW%NLAYER
    WHERE (ZPATCH(:,JPATCH)>0. .AND. TPSNOW%RHO(:,JLAYER,JPATCH)/=XUNDEF)
      ZWRHO(:,JPATCH) = ZWRHO(:,JPATCH) + TPSNOW%RHO(:,JLAYER,JPATCH) * ZDEPTH(:,JLAYER,JPATCH)
    ELSEWHERE
      ZWRHO(:,JPATCH) = XUNDEF
    END WHERE
  END DO
END DO
!
!* modification of rho: coherence between rho profile, total snow and total depth
DO JPATCH=1,KPATCH
  DO JLAYER=1,TPSNOW%NLAYER
    WHERE(ZPATCH(:,JPATCH)>0. .AND. ZWRHO(:,JPATCH)/=0. .AND. ZWRHO(:,JPATCH)/=XUNDEF)
      TPSNOW%RHO(:,JLAYER,JPATCH) = TPSNOW%RHO(:,JLAYER,JPATCH) * ZW(:,JPATCH) / ZWRHO(:,JPATCH)
    ELSEWHERE
      TPSNOW%RHO(:,JLAYER,JPATCH) = XUNDEF
    END WHERE
  END DO
END DO
!
!* snow content profile for each grid level
DO JPATCH=1,KPATCH
  DO JLAYER=1,TPSNOW%NLAYER
    WHERE(ZPATCH(:,JPATCH)>0.)
      TPSNOW%WSNOW(:,JLAYER,JPATCH) = TPSNOW%RHO(:,JLAYER,JPATCH) * ZDEPTH(:,JLAYER,JPATCH)
    ELSEWHERE
      TPSNOW%WSNOW(:,JLAYER,JPATCH) = XUNDEF
    END WHERE
  END DO
END DO
!
DEALLOCATE(ZWRHO)
!
!----------------------------------------------------------------------------
!
!*      6.     Albedo and snow heat content
!              ----------------------------
!
!* albedo
YSNSURF='A'//HSURF
CALL PREP_HOR_SNOW_FIELD(HPROGRAM,HFILE,HFILETYPE,KLUOUT,OUNIF,       &
                          YSNSURF,KPATCH,KL,TPSNOW,                    &
                          PUNIF_WSNOW, PUNIF_RSNOW,                    &
                          PUNIF_TSNOW, PUNIF_ASNOW,                    &
                          PDEPTH=ZDEPTH,PPATCH=ZPATCH                  ) 
!
!* heat in snowpack profile
YSNSURF='H'//HSURF
CALL PREP_HOR_SNOW_FIELD(HPROGRAM,HFILE,HFILETYPE,KLUOUT,OUNIF,       &
                          YSNSURF,KPATCH,KL,TPSNOW,                    &
                          PUNIF_WSNOW, PUNIF_RSNOW,                    &
                          PUNIF_TSNOW, PUNIF_ASNOW,                    &
                          PDEPTH=ZDEPTH,PPATCH=ZPATCH                  ) 
!
!----------------------------------------------------------------------------
!
!*      7.     Deallocations
!
DEALLOCATE(ZD      )
DEALLOCATE(ZW      )
DEALLOCATE(ZDEPTH  )
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_SNOW_FIELDS:PREP_HOR_SNOW_FIELDS',1,ZHOOK_HANDLE)
!
!----------------------------------------------------------------------------
!
END SUBROUTINE PREP_HOR_SNOW_FIELDS
