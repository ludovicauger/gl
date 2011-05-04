!     ##########################
      MODULE MODI_READ_PGD_ISBA_n
!     ##########################
INTERFACE
      SUBROUTINE READ_PGD_ISBA_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_PGD_ISBA_n
!
END INTERFACE
END MODULE MODI_READ_PGD_ISBA_n
!
!     #########################################
      SUBROUTINE READ_PGD_ISBA_n(HPROGRAM)
!     #########################################
!
!!****  *READ_PGD_ISBA_n* - routine to initialise ISBA physiographic variables 
!!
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
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!!      P. Le Moigne  12/2004 : add type of photosynthesis
!!      B. Decharme      2008 : add XWDRAIN
!!      B. Decharme   06/2009 : add topographic index statistics
!!      A.L. Gibelin 04/2009 : dimension NBIOMASS for ISBA-A-gs
!!
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
USE MODD_ISBA_n, ONLY : NPATCH, TTIME, XCOVER, XZS, CISBA,         &
                         CPHOTO, CRUNOFF, XCLAY, XSAND,             &
                         NGROUND_LAYER, NNBIOMASS,                  &
                         XAOSIP, XAOSIM, XAOSJP, XAOSJM,            &
                         XHO2IP, XHO2IM, XHO2JP, XHO2JM,            &
                         XSSO_SLOPE, XSSO_STDEV, XRUNOFFB,          &
                         XZ0EFFJPDIR, LCOVER, LECOCLIMAP,           &
                         XWDRAIN, XTI_MIN, XTI_MAX, XTI_MEAN,       &
                         XTI_STD, XTI_SKEW  
USE MODD_ISBA_GRID_n, ONLY : XLAT, XLON, XMESH_SIZE, CGRID, XGRID_PAR, NDIM
USE MODD_GR_BIOG_n,   ONLY : XISOPOT, XMONOPOT
USE MODD_CH_ISBA_n,   ONLY : LCH_BIO_FLUX
!
USE MODI_READ_SURF
USE MODI_READ_GRID
USE MODI_READ_LCOVER
USE MODI_READ_PGD_ISBA_PAR_n
USE MODD_SURF_PAR,   ONLY:XUNDEF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! Error code after redding
!
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
!
!
INTEGER :: JCOVER  ! loop counter on cover types
INTEGER :: JLAYER  ! loop counter on layers
INTEGER :: IVERSION   ! surface version
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!* 1D physical dimension
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_PGD_ISBA_N:READ_PGD_ISBA_N',0,ZHOOK_HANDLE)
YRECFM='SIZE_NATURE'
CALL GET_TYPE_DIM_n('NATURE',NDIM)
!
!
!*       2.     Dimension initializations:
!               -------------------------
!
!* soil scheme
!
YRECFM='ISBA'
CALL READ_SURF(HPROGRAM,YRECFM,CISBA,IRESP)
!
!* type of photosynthesis
!
YRECFM='PHOTO'
CALL READ_SURF(HPROGRAM,YRECFM,CPHOTO,IRESP)
!
!* number of soil layers
!
YRECFM='GROUND_LAYER'
CALL READ_SURF(HPROGRAM,YRECFM,NGROUND_LAYER,IRESP)
!
!* number of biomass pools
!
YRECFM='VERSION'
CALL READ_SURF(HPROGRAM,YRECFM,IVERSION,IRESP)
!
IF (IVERSION>=6) THEN
  YRECFM='NBIOMASS'
  CALL READ_SURF(HPROGRAM,YRECFM,NNBIOMASS,IRESP)
ENDIF
!
!* number of tiles
!
YRECFM='PATCH_NUMBER'
CALL READ_SURF(HPROGRAM,YRECFM,NPATCH,IRESP)
!
!
!
!*       3.     Physiographic data fields:
!               -------------------------
!
!
!*       3.1    Cover classes :
!               -------------
!
ALLOCATE(LCOVER(JPCOVER))
CALL READ_LCOVER(HPROGRAM,LCOVER)
!
ALLOCATE(XCOVER(NDIM,JPCOVER))
!
XCOVER=0.
!
DO JCOVER=1,JPCOVER
  WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
!
  IF (LCOVER(JCOVER)) THEN
      CALL READ_SURF(HPROGRAM,YRECFM,XCOVER(:,JCOVER),IRESP)
   ENDIF
END DO
!
!*       3.2    Orography :
!               ---------
!
!
ALLOCATE(XZS(NDIM))
YRECFM='ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XZS(:),IRESP)
!
!
!* latitude, longitude, mesh size, and heading of JP axis (deg from N clockwise)
!
ALLOCATE(XLAT       (NDIM))
ALLOCATE(XLON       (NDIM))
ALLOCATE(XMESH_SIZE (NDIM))
ALLOCATE(XZ0EFFJPDIR(NDIM))
CALL READ_GRID(HPROGRAM,CGRID,XGRID_PAR,XLAT,XLON,XMESH_SIZE,IRESP,XZ0EFFJPDIR)
!
!* clay fraction : attention, seul un niveau est present dans le fichier
!* on rempli tout les niveaux de  XCLAY avec les valeurs du fichiers
!
ALLOCATE(XCLAY(NDIM,NGROUND_LAYER))
YRECFM='CLAY'
CALL READ_SURF(HPROGRAM,YRECFM,XCLAY(:,1),IRESP)
DO JLAYER=2,NGROUND_LAYER
  XCLAY(:,JLAYER)=XCLAY(:,1)
END DO
!
!* sand fraction
!
ALLOCATE(XSAND(NDIM,NGROUND_LAYER))
YRECFM='SAND'
CALL READ_SURF(HPROGRAM,YRECFM,XSAND(:,1),IRESP)
DO JLAYER=2,NGROUND_LAYER
  XSAND(:,JLAYER)=XSAND(:,1)
END DO
!
!* subgrid-scale orography parameters to compute dynamical roughness length
!
ALLOCATE(XAOSIP(NDIM))
YRECFM='AOSIP'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSIP,IRESP)
!
ALLOCATE(XAOSIM(NDIM))
YRECFM='AOSIM'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSIM,IRESP)

ALLOCATE(XAOSJP(NDIM))
YRECFM='AOSJP'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSJP,IRESP)
!
ALLOCATE(XAOSJM(NDIM))
YRECFM='AOSJM'
CALL READ_SURF(HPROGRAM,YRECFM,XAOSJM,IRESP)
!
ALLOCATE(XHO2IP(NDIM))
YRECFM='HO2IP'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2IP,IRESP)
!
ALLOCATE(XHO2IM(NDIM))
YRECFM='HO2IM'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2IM,IRESP)
!
ALLOCATE(XHO2JP(NDIM))
YRECFM='HO2JP'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2JP,IRESP)
!
ALLOCATE(XHO2JM(NDIM))
YRECFM='HO2JM'
CALL READ_SURF(HPROGRAM,YRECFM,XHO2JM,IRESP)
!
!* orographic parameter to compute effective surface of energy exchanges
!
ALLOCATE(XSSO_SLOPE(NDIM))
YRECFM='SSO_SLOPE'
CALL READ_SURF(HPROGRAM,YRECFM,XSSO_SLOPE,IRESP)
!
!* orographic standard deviation for subgrid-scale orographic drag
!
ALLOCATE(XSSO_STDEV(NDIM))
YRECFM='SSO_STDEV'
CALL READ_SURF(HPROGRAM,YRECFM,XSSO_STDEV(:),IRESP)
!
!* orographic runoff coefficient
!
ALLOCATE(XRUNOFFB(NDIM))
YRECFM='RUNOFFB'
CALL READ_SURF(HPROGRAM,YRECFM,XRUNOFFB,IRESP)
!
!* subgrid drainage coefficient
!
ALLOCATE(XWDRAIN(NDIM))
IF (IVERSION<=3) THEN
  XWDRAIN = 0.
ELSE
  YRECFM='WDRAIN'
  CALL READ_SURF(HPROGRAM,YRECFM,XWDRAIN,IRESP)
ENDIF
!
!* topographic index statistics
!
IF(CRUNOFF=='SGH '.AND.IVERSION>=5) THEN 
!
  ALLOCATE(XTI_MIN(NDIM))
  ALLOCATE(XTI_MAX(NDIM))
  ALLOCATE(XTI_MEAN(NDIM))
  ALLOCATE(XTI_STD(NDIM))
  ALLOCATE(XTI_SKEW(NDIM))
!
  YRECFM='TI_MIN'
  CALL READ_SURF(HPROGRAM,YRECFM,XTI_MIN,IRESP)
!
  YRECFM='TI_MAX'
  CALL READ_SURF(HPROGRAM,YRECFM,XTI_MAX,IRESP)
!
  YRECFM='TI_MEAN'
  CALL READ_SURF(HPROGRAM,YRECFM,XTI_MEAN,IRESP)
!
  YRECFM='TI_STD'
  CALL READ_SURF(HPROGRAM,YRECFM,XTI_STD,IRESP)
!
  YRECFM='TI_SKEW'
  CALL READ_SURF(HPROGRAM,YRECFM,XTI_SKEW,IRESP)
!
ELSE
!
  ALLOCATE(XTI_MIN(0))
  ALLOCATE(XTI_MAX(0))
  ALLOCATE(XTI_MEAN(0))
  ALLOCATE(XTI_STD(0))
  ALLOCATE(XTI_SKEW(0))
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!* biogenic chemical emissions
!
IF (LCH_BIO_FLUX) THEN
  ALLOCATE(XISOPOT(NDIM))
  YRECFM='EMIS_ISOPOT'
  CALL READ_SURF(HPROGRAM,YRECFM,XISOPOT,IRESP)
  !
  ALLOCATE(XMONOPOT(NDIM))
  YRECFM='EMIS_MONOPOT'
  CALL READ_SURF(HPROGRAM,YRECFM,XMONOPOT,IRESP)
ELSE
  ALLOCATE(XISOPOT (0))
  ALLOCATE(XMONOPOT(0))
END IF
!
!-------------------------------------------------------------------------------
!
!*       4.     Physiographic data fields not to be computed by ecoclimap
!               ---------------------------------------------------------
!
CALL READ_LECOCLIMAP(HPROGRAM,LECOCLIMAP)
!
IF (.NOT. LECOCLIMAP) CALL READ_PGD_ISBA_PAR_n(HPROGRAM)
IF (LHOOK) CALL DR_HOOK('MODI_READ_PGD_ISBA_N:READ_PGD_ISBA_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_PGD_ISBA_n
