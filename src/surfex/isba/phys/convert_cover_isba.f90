!     #########################
      MODULE MODI_CONVERT_COVER_ISBA
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
!
      SUBROUTINE CONVERT_COVER_ISBA   (HISBA,KDECADE,PCOVER,HPHOTO,        &
                                       PVEG,                               &
                                       PLAI,PRSMIN,PGAMMA,PWRMAX_CF,       &
                                       PRGL,PCV,PDG,PZ0,PZ0_O_Z0H,         &
                                       PALBNIR_VEG,PALBVIS_VEG,PALBUV_VEG, &
                                       PEMIS_ECO,                          &
                                       PVEGTYPE,PROOTFRAC,                 &
                                       PGMES,PBSLAI,PLAIMIN,PSEFOLD,PGC,   &
                                       PDMAX, PF2I, OSTRESS,               &
                                       PH_TREE, PRE25,                     &
                                       PCE_NITRO, PCF_NITRO, PCNA_NITRO,   &
                                       TPSEED, TPREAP, PWATSUP, PIRRIG     )
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=*),     INTENT(IN)    :: HISBA   ! type of soil (Force-Restore OR Diffusion)
INTEGER,              INTENT(IN)    :: KDECADE
REAL, DIMENSION(:,:), INTENT(IN)    :: PCOVER
CHARACTER(LEN=*),     INTENT(IN)    :: HPHOTO  ! type of photosynthesis

REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PVEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PLAI
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PRSMIN
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PGAMMA
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PWRMAX_CF
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PRGL
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCV
REAL, DIMENSION(:,:,:), OPTIONAL, INTENT(OUT)   :: PDG
REAL, DIMENSION(:,:,:), OPTIONAL, INTENT(OUT)   :: PROOTFRAC
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PZ0
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PZ0_O_Z0H
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PALBNIR_VEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PALBVIS_VEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PALBUV_VEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PEMIS_ECO
!
REAL, DIMENSION(:,:), OPTIONAL, INTENT(OUT)   :: PVEGTYPE
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PGMES
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PRE25
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PBSLAI
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PLAIMIN
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PSEFOLD
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PGC
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PF2I
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PDMAX
LOGICAL, DIMENSION(:,:),OPTIONAL, INTENT(OUT)   :: OSTRESS
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PH_TREE
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCE_NITRO
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCF_NITRO
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCNA_NITRO
!
TYPE(DATE_TIME), DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: TPSEED
TYPE(DATE_TIME), DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: TPREAP
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PWATSUP
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PIRRIG
!
END SUBROUTINE CONVERT_COVER_ISBA
!
END INTERFACE
!
END MODULE MODI_CONVERT_COVER_ISBA
!
!-------------------------------------------------------------------------------
!
!     ##############################################################
      SUBROUTINE CONVERT_COVER_ISBA   (HISBA,KDECADE,                      &
                                       PCOVER, HPHOTO,                     &
                                       PVEG,                               &
                                       PLAI,PRSMIN,PGAMMA,PWRMAX_CF,       &
                                       PRGL,PCV,PDG,PZ0,PZ0_O_Z0H,         &
                                       PALBNIR_VEG,PALBVIS_VEG,PALBUV_VEG, &
                                       PEMIS_ECO,                          &
                                       PVEGTYPE,PROOTFRAC,                 &
                                       PGMES,PBSLAI,PLAIMIN,PSEFOLD,PGC,   &
                                       PDMAX, PF2I, OSTRESS, PH_TREE,PRE25,&
                                       PCE_NITRO, PCF_NITRO, PCNA_NITRO,   &
                                       TPSEED, TPREAP, PWATSUP, PIRRIG     )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################################
!
!!**** *CONVERT_COVER* convert surface cover classes into secondary 
!!                     physiographic variables for ISBA
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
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
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original   01/2004
!!    
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_COVER,     ONLY : XDATA_LAI, XDATA_H_TREE, XDATA_VEGTYPE, &
                                XDATA_VEG, XDATA_Z0, XDATA_Z0_O_Z0H,    &
                                XDATA_EMIS_ECO, XDATA_GAMMA, XDATA_CV,  &
                                XDATA_RGL, XDATA_RSMIN, XDATA_DG,       &
                                XDATA_ALBNIR_VEG, XDATA_ALBVIS_VEG,     &
                                XDATA_ALBUV_VEG,                        &
                                XDATA_GMES, XDATA_BSLAI, XDATA_LAIMIN,  &
                                XDATA_SEFOLD, XDATA_GC, XDATA_WRMAX_CF, &
                                XDATA_CUM_ROOT_FRAC, XDATA_STRESS,      &
                                XDATA_DMAX, XDATA_F2I, XDATA_RE25,      &
                                XDATA_CE_NITRO, XDATA_CF_NITRO,         &
                                XDATA_CNA_NITRO,                        &
                                XDATA_GMES_ST, XDATA_BSLAI_ST,          &
                                XDATA_SEFOLD_ST, XDATA_GC_ST,           &
                                XDATA_DMAX_ST, XDATA_WATSUP,            &
                                TDATA_SEED, TDATA_REAP,XDATA_IRRIG

USE MODD_DATA_COVER_PAR, ONLY : NVEGTYPE, JPCOVER
USE MODD_DATA_COVER, ONLY : XDATA_NATURE
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_TYPE_DATE_SURF
!
USE MODI_AV_PGD
USE MODI_SURF_PATCH
USE MODI_INI_DATA_SOIL
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=*),       INTENT(IN)    :: HISBA   ! type of soil (Force-Restore OR Diffusion)
INTEGER,                INTENT(IN)    :: KDECADE
REAL, DIMENSION(:,:),   INTENT(IN)    :: PCOVER
CHARACTER(LEN=*),       INTENT(IN)    :: HPHOTO  ! type of photosynthesis
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PVEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PLAI
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PRSMIN
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PGAMMA
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PWRMAX_CF
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PRGL
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCV
REAL, DIMENSION(:,:,:), OPTIONAL, INTENT(OUT)   :: PDG
REAL, DIMENSION(:,:,:), OPTIONAL, INTENT(OUT)   :: PROOTFRAC
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PZ0
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PZ0_O_Z0H
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PALBNIR_VEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PALBVIS_VEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PALBUV_VEG
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PEMIS_ECO
!
REAL, DIMENSION(:,:), OPTIONAL, INTENT(OUT)   :: PVEGTYPE
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PGMES
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PRE25
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PBSLAI
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PLAIMIN
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PSEFOLD
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PGC
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PDMAX
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PF2I
LOGICAL, DIMENSION(:,:),OPTIONAL, INTENT(OUT)   :: OSTRESS
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PH_TREE
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCE_NITRO
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCF_NITRO
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PCNA_NITRO
!
TYPE(DATE_TIME), DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: TPSEED
TYPE(DATE_TIME), DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: TPREAP
!
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PWATSUP
REAL, DIMENSION(:,:),   OPTIONAL, INTENT(OUT)   :: PIRRIG
!
!*    0.2    Declaration of local variables
!            ------------------------------
! calculation of veg from lai in the pixel
REAL, DIMENSION (:,:), ALLOCATABLE           :: ZWORK      ! work array
REAL, DIMENSION (JPCOVER, NVEGTYPE)          :: ZDATA_DG   !        "
REAL, DIMENSION (JPCOVER, NVEGTYPE)          :: ZDATA_ROOT !        "
!
INTEGER :: JLAYER ! loop counter on surface layers
INTEGER :: JVEG   ! loop counter on vegetation types
INTEGER :: JPATCH ! loop counter on patches
!
INTEGER :: IGROUND! number of ground layers
!-------------------------------------------------------------------------------
!
!*    2.      SECONDARY VARIABLES
!             -------------------
!
!*    2.1     fields on natural surfaces only, taking into account patches/ 
!             -------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CONVERT_COVER_ISBA',0,ZHOOK_HANDLE)
IF (PRESENT(PH_TREE)) &
CALL AV_PGD (PH_TREE ,PCOVER ,XDATA_H_TREE (:,:) ,'TRE','ARI')
!
DO JVEG=1,NVEGTYPE
  IF (PRESENT(PVEGTYPE)) &
  CALL AV_PGD (PVEGTYPE(:,JVEG),PCOVER ,XDATA_VEGTYPE(:,JVEG),'NAT','ARI')
END DO
!
! vegetation fraction
! -------------------
!
IF (PRESENT(PVEG)) &
CALL AV_PGD (PVEG ,PCOVER ,XDATA_VEG (:,KDECADE,:),'NAT','ARI')
!
! Leaf Aera Index
! ---------------
!
IF (PRESENT(PLAI)) &
CALL AV_PGD (PLAI ,PCOVER ,XDATA_LAI (:,KDECADE,:),'VEG','ARI',KDECADE=KDECADE)
!
! roughness length
! ----------------
!
IF (PRESENT(PZ0)) &
CALL AV_PGD (PZ0 ,PCOVER ,XDATA_Z0 (:,KDECADE,:),'NAT','CDN')
!
IF (PRESENT(PZ0_O_Z0H)) &
CALL AV_PGD (PZ0_O_Z0H ,PCOVER ,XDATA_Z0_O_Z0H (:,:),'NAT','ARI')
!
!
!emis-eco
!--------
!
IF (PRESENT(PEMIS_ECO)) &
CALL AV_PGD (PEMIS_ECO ,PCOVER ,XDATA_EMIS_ECO (:,KDECADE,:),'NAT','ARI')
! 
!---------------------------------------------------------------------------------
! 
!* 1/Rsmin
!
IF (PRESENT(PRSMIN)) THEN
  IF (SIZE(PRSMIN)>0) &
  CALL AV_PGD (PRSMIN,PCOVER ,XDATA_RSMIN,'LAI','INV',KDECADE=KDECADE)
END IF
!
!* other vegetation parameters
!
IF (PRESENT(PGAMMA)) &
CALL AV_PGD (PGAMMA     ,PCOVER ,XDATA_GAMMA   (:,:),'VEG','ARI',KDECADE=KDECADE)
IF (PRESENT(PWRMAX_CF)) &
CALL AV_PGD (PWRMAX_CF  ,PCOVER ,XDATA_WRMAX_CF(:,:),'VEG','ARI',KDECADE=KDECADE)
!
!
IF (PRESENT(PRGL)) &
CALL AV_PGD (PRGL       ,PCOVER ,XDATA_RGL   (:,:),'VEG','ARI',KDECADE=KDECADE)
IF (PRESENT(PCV)) &
CALL AV_PGD (PCV        ,PCOVER ,XDATA_CV    (:,:),'VEG','INV',KDECADE=KDECADE)
!
!---------------------------------------------------------------------------------
!
!* soil layers
!  -----------
!
!* definition of soil layers and cumulative root fraction
!
IGROUND = SIZE(PDG,2)
!
CALL INI_DATA_SOIL(HISBA,IGROUND)
!
!* soil layers
!
IF (PRESENT(PDG)) THEN
  ALLOCATE(ZWORK(SIZE(PDG,1),SIZE(PDG,3)))
  DO JLAYER=1,IGROUND
    DO JVEG=1,NVEGTYPE
      ZDATA_DG(:,JVEG) = XDATA_DG    (:,JLAYER,JVEG)
    END DO
    CALL AV_PGD (ZWORK(:,:),PCOVER ,ZDATA_DG    (:,:),'NAT','ARI')
    DO JPATCH=1,SIZE(PDG,3)
      PDG(:,JLAYER,JPATCH) = ZWORK(:,JPATCH)
    END DO
  END DO
  DEALLOCATE(ZWORK)
END IF
!
!* cumulative root fraction
!
IF (PRESENT(PROOTFRAC)) THEN
  ALLOCATE(ZWORK(SIZE(PROOTFRAC,1),SIZE(PROOTFRAC,3)))
  DO JLAYER=1,IGROUND
    DO JVEG=1,NVEGTYPE
      ZDATA_ROOT(:,JVEG) = XDATA_CUM_ROOT_FRAC(:,JLAYER,JVEG)
    END DO
    CALL AV_PGD (ZWORK(:,:),PCOVER ,ZDATA_ROOT(:,:),'NAT','ARI')
    DO JPATCH=1,SIZE(PDG,3)
      PROOTFRAC(:,JLAYER,JPATCH) = ZWORK(:,JPATCH)
    END DO
  END DO
  DEALLOCATE(ZWORK)
END IF
!
!---------------------------------------------------------------------------------
IF (PRESENT(PALBNIR_VEG)) &
CALL AV_PGD (PALBNIR_VEG,PCOVER ,XDATA_ALBNIR_VEG(:,:),'VEG','ARI',KDECADE=KDECADE)
IF (PRESENT(PALBVIS_VEG)) &
CALL AV_PGD (PALBVIS_VEG,PCOVER ,XDATA_ALBVIS_VEG(:,:),'VEG','ARI',KDECADE=KDECADE)
IF (PRESENT(PALBUV_VEG)) &
CALL AV_PGD (PALBUV_VEG, PCOVER ,XDATA_ALBUV_VEG (:,:),'VEG','ARI',KDECADE=KDECADE)

IF (HPHOTO == 'AST' .OR. HPHOTO == 'LST' .OR. HPHOTO == 'NIT')  THEN

   IF (PRESENT(PGMES)) THEN
     IF (SIZE(PGMES)>0) &
     CALL AV_PGD (PGMES  ,PCOVER ,XDATA_GMES_ST  (:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PBSLAI)) THEN
     IF (SIZE(PBSLAI)>0) &
     CALL AV_PGD (PBSLAI ,PCOVER ,XDATA_BSLAI_ST (:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PSEFOLD)) THEN
     IF (SIZE(PSEFOLD)>0) &
     CALL AV_PGD (PSEFOLD,PCOVER ,XDATA_SEFOLD_ST(:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PGC)) THEN
     IF (SIZE(PGC)>0) &
     CALL AV_PGD (PGC    ,PCOVER ,XDATA_GC_ST    (:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PDMAX)) THEN
     IF (SIZE(PDMAX)>0) &
     CALL AV_PGD (PDMAX  ,PCOVER ,XDATA_DMAX_ST  (:,:),'TRE','ARI',KDECADE=KDECADE)
   END IF

ELSE

   IF (PRESENT(PGMES)) THEN
     IF (SIZE(PGMES)>0) &
     CALL AV_PGD (PGMES  ,PCOVER ,XDATA_GMES  (:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PBSLAI)) THEN
     IF (SIZE(PBSLAI)>0) &
     CALL AV_PGD (PBSLAI ,PCOVER ,XDATA_BSLAI (:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PSEFOLD)) THEN
     IF (SIZE(PSEFOLD)>0) &
     CALL AV_PGD (PSEFOLD,PCOVER ,XDATA_SEFOLD(:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PGC)) THEN
     IF (SIZE(PGC)>0) &
     CALL AV_PGD (PGC    ,PCOVER ,XDATA_GC    (:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF

   IF (PRESENT(PDMAX)) THEN
     IF (SIZE(PDMAX)>0) &
     CALL AV_PGD (PDMAX  ,PCOVER ,XDATA_DMAX  (:,:),'TRE','ARI',KDECADE=KDECADE)
   END IF

ENDIF

IF (PRESENT(PRE25)) THEN
  IF (SIZE(PRE25)>0) &
  CALL AV_PGD (PRE25  ,PCOVER ,XDATA_RE25  (:,:),'NAT','ARI')
END IF

IF (PRESENT(PLAIMIN)) THEN
  IF (SIZE(PLAIMIN)>0) &
  CALL AV_PGD (PLAIMIN,PCOVER ,XDATA_LAIMIN(:,:),'VEG','ARI',KDECADE=KDECADE)
END IF

IF (PRESENT(PCE_NITRO)) THEN
  IF (SIZE(PCE_NITRO)>0) &
  CALL AV_PGD (PCE_NITRO  ,PCOVER ,XDATA_CE_NITRO  (:,:),'VEG','ARI',KDECADE=KDECADE)
END IF

IF (PRESENT(PCF_NITRO)) THEN
  IF (SIZE(PCF_NITRO)>0) &
  CALL AV_PGD (PCF_NITRO  ,PCOVER ,XDATA_CF_NITRO  (:,:),'VEG','ARI',KDECADE=KDECADE)
END IF

IF (PRESENT(PCNA_NITRO)) THEN
  IF (SIZE(PCNA_NITRO)>0) &
  CALL AV_PGD (PCNA_NITRO  ,PCOVER ,XDATA_CNA_NITRO(:,:),'VEG','ARI',KDECADE=KDECADE)
END IF

IF (PRESENT(PF2I)) THEN
  IF (SIZE(PF2I)>0) &
  CALL AV_PGD (PF2I   ,PCOVER ,XDATA_F2I   (:,:),'VEG','ARI',KDECADE=KDECADE)
END IF
!
IF (PRESENT(OSTRESS)) THEN
  IF (SIZE(OSTRESS)>0) THEN
    ALLOCATE(ZWORK(SIZE(OSTRESS,1),SIZE(OSTRESS,2)))
    CALL AV_PGD (ZWORK,PCOVER ,XDATA_STRESS(:,:),'VEG','ARI',KDECADE=KDECADE)
    WHERE (ZWORK<0.5) 
      OSTRESS = .FALSE.
    ELSEWHERE
      OSTRESS = .TRUE.
    END WHERE
    DEALLOCATE(ZWORK)
  END IF
END IF
!
IF (HPHOTO == 'LAI' .OR. HPHOTO == 'LST' .OR. HPHOTO == 'NIT')  THEN
   !
   ! date of seeding
   ! ---------------
   !
   IF (PRESENT(TPSEED)) THEN
     IF (SIZE(TPSEED)>0) &
     CALL AV_PGD (TPSEED ,PCOVER ,TDATA_SEED(:,:),'VEG','MAJ',KDECADE=KDECADE)
   END IF
   !
   ! date of reaping
   ! ---------------
   !
   IF (PRESENT(TPREAP)) THEN
     IF (SIZE(TPREAP)>0) &
     CALL AV_PGD (TPREAP ,PCOVER ,TDATA_REAP(:,:),'VEG','MAJ',KDECADE=KDECADE)
   END IF
   !
   ! fraction of irrigated surface
   ! ---------------------------
   !
   IF (PRESENT(PIRRIG)) THEN
     IF (SIZE(PIRRIG)>0) &
     CALL AV_PGD (PIRRIG ,PCOVER ,XDATA_IRRIG(:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF
   !
   ! water supply for irrigation
   ! ---------------------------
   !
   IF (PRESENT(PWATSUP)) THEN
     IF (SIZE(PWATSUP)>0) &
     CALL AV_PGD (PWATSUP ,PCOVER ,XDATA_WATSUP(:,:),'VEG','ARI',KDECADE=KDECADE)
   END IF
!
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('CONVERT_COVER_ISBA',1,ZHOOK_HANDLE)
END SUBROUTINE CONVERT_COVER_ISBA
