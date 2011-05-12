!     ##########################
      MODULE MODI_WRITESURF_ISBA_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE WRITESURF_ISBA_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
!
END SUBROUTINE WRITESURF_ISBA_n
!
END INTERFACE
END MODULE MODI_WRITESURF_ISBA_n
!
!     #####################################
      SUBROUTINE WRITESURF_ISBA_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################
!
!!****  *WRITESURF_ISBA_n* - writes ISBA prognostic fields
!!                        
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
!!      P. LeMoigne 12/2004 : correct dimensionning if more than 10 layers in
!!                            the soil (diffusion version)
!!      B. Decharme  2008    : Floodplains
!!      B. Decharme  01/2009 : Optional Arpege deep soil temperature write
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_ISBA_n, ONLY : NPATCH, NGROUND_LAYER, CPHOTO,      &
                        XTG, XWG, XWGI, XWR, XLAI, TSNOW,   &
                        XRESA, XAN, XANFM, XLE, XANDAY,     &
                        TTIME,                              &
                        XRESPBSTR, XRESPBSTR2,              &
                        XBIOMASSTR2_LAST,XBIOMASSTR2,       &
                        XBIOMASS_LAST,XBIOMASSTR_LAST,      &
                        LFLOOD, XZ0_FLOOD, LTEMP_ARP,       &
                        NTEMPLAYER_ARP
!
USE MODD_ASSIM, ONLY : LASSIM, CASSIM
!
USE MODI_WRITE_SURF
USE MODI_WRITESURF_GR_SNOW
USE MODD_DST_n
USE MODD_DST_SURF
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
CHARACTER(LEN=4 ) :: YLVL
CHARACTER(LEN=100):: YCOMMENT       ! Comment string
CHARACTER(LEN=14) :: YFORM          ! Writing format
!
INTEGER :: JLAYER ! loop counter on soil layers
!
REAL, DIMENSION(:,:),ALLOCATABLE  :: ZWORK      ! 2D array to write data in file
!
INTEGER :: IWORK   ! Work integer
!
INTEGER :: JSV, JPATCH
!
!------------------------------------------------------------------------------
!
!*       2.     Prognostic fields:
!               -----------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITESURF_ISBA_N',0,ZHOOK_HANDLE)
ALLOCATE(ZWORK(SIZE(XTG,1),SIZE(XTG,3)))
!* soil temperatures
!
IF(LTEMP_ARP)THEN
  IWORK=NTEMPLAYER_ARP
ELSE
  IWORK=NGROUND_LAYER
ENDIF
!
DO JLAYER=1,IWORK
  WRITE(YLVL,'(I4)') JLAYER
  YRECFM='TG'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A6,I1.1,A4)'
  IF (JLAYER >= 10)  YFORM='(A6,I2.2,A4)'
  WRITE(YCOMMENT,FMT=YFORM) 'X_Y_TG',JLAYER,' (K)'
  ZWORK=XTG(:,JLAYER,:)
  CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HCOMMENT=YCOMMENT)
END DO
!
!
!* soil liquid water content
!
DO JLAYER=1,NGROUND_LAYER
  WRITE(YLVL,'(I4)') JLAYER
  YRECFM='WG'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A6,I1.1,A8)'
  IF (JLAYER >= 10)  YFORM='(A6,I2.2,A8)'
  WRITE(YCOMMENT,FMT=YFORM) 'X_Y_WG',JLAYER,' (m3/m3)'
  ZWORK=XWG(:,JLAYER,:)
  CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HCOMMENT=YCOMMENT)
END DO
!
!
!* soil ice water content
!
DO JLAYER=1,NGROUND_LAYER
  WRITE(YLVL,'(I4)') JLAYER
  YRECFM='WGI'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  YFORM='(A7,I1.1,A8)'
  IF (JLAYER >= 10)  YFORM='(A7,I2.2,A8)'
  WRITE(YCOMMENT,YFORM) 'X_Y_WGI',JLAYER,' (m3/m3)'
  ZWORK=XWGI(:,JLAYER,:)
  CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK,IRESP,HCOMMENT=YCOMMENT)
END DO
!
DEALLOCATE(ZWORK)
!
!* water intercepted on leaves
!
YRECFM='WR'
YCOMMENT='X_Y_WR (kg/m2)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XWR(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!* roughness length of Flood water
!
IF(LFLOOD)THEN
  YRECFM='Z0_FLOOD'
  YCOMMENT='X_Y_Z0_FLOOD (-)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XZ0_FLOOD(:,:),IRESP,HCOMMENT=YCOMMENT)
ENDIF
!
!* Leaf Area Index
!
IF (CPHOTO/='NON' .AND. CPHOTO/='AGS' .AND. CPHOTO/='AST') THEN
  !
  YRECFM='LAI'

  IF(LASSIM) THEN
    IF(CASSIM=='PLUS ') THEN
        YRECFM='LAIp'
    ELSEIF(CASSIM=='AVERA') THEN
        YRECFM='LAIa'
    ELSEIF(CASSIM=='2DVAR') THEN
        YRECFM='LAI'
    ENDIF
  ENDIF

  YCOMMENT='X_Y_LAI (m2/m2)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XLAI(:,:),IRESP,HCOMMENT=YCOMMENT)
END IF
!
!* snow mantel
!
CALL WRITESURF_GR_SNOW(HPROGRAM,'VEG',NPATCH,TSNOW  )
!
!-------------------------------------------------------------------------------
!
!*       4.  Semi-prognostic variables
!            -------------------------
!
!
!* aerodynamical resistance
!
YRECFM='RESA'
YCOMMENT='X_Y_RESA (s/m)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XRESA(:,:),IRESP,HCOMMENT=YCOMMENT)
!
!
!* ISBA-AGS variables
!
IF (CPHOTO/='NON') THEN
  YRECFM='AN'
  YCOMMENT='X_Y_AN (?)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XAN(:,:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='ANDAY'
  YCOMMENT='X_Y_ANDAY (?)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XANDAY(:,:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='ANFM'
  YCOMMENT='X_Y_ANFM (?)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XANFM(:,:),IRESP,HCOMMENT=YCOMMENT)
!
  YRECFM='LE_AGS'
  YCOMMENT='X_Y_LE_AGS (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XLE(:,:),IRESP,HCOMMENT=YCOMMENT)
END IF
!
IF (CPHOTO=='NIT') THEN
  YRECFM='RESPBSTR'
  YCOMMENT='X_Y_RESPBSTR (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XRESPBSTR(:,:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='RESPBSTR2'
  YCOMMENT='X_Y_RESPBSTR2 (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XRESPBSTR2(:,:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='BIOMASSTR2'
  YCOMMENT='X_Y_BIOMASSTR2 (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XBIOMASSTR2(:,:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='BIOMASSTR2_L'
  YCOMMENT='X_Y_BIOMASSTR2_L (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XBIOMASSTR2_LAST(:,:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='BIOMASS_LAST'
  YCOMMENT='X_Y_BIOMASS_LAST (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XBIOMASS_LAST(:,:),IRESP,HCOMMENT=YCOMMENT)
  !
  YRECFM='BIOMASSTR_L'
  YCOMMENT='X_Y_BIOMASSTR_L (W/m2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XBIOMASSTR_LAST(:,:),IRESP,HCOMMENT=YCOMMENT)
  !
END IF
!
IF (CDSTYN=='Y')THEN
  ALLOCATE(ZWORK(SIZE(XSFDSTM,1),SIZE(XSFDSTM,3)))
  DO JSV = 1,NDSTMDE ! for all dust modes
    WRITE(YRECFM,'(A8,I3.3)')'FLX_DSTM',JSV
    YCOMMENT='X_Y_'//YRECFM//' (kg/m2)'
    DO JPATCH=1,NPATCH
      ZWORK(:,JPATCH) = XSFDSTM(:,JSV,JPATCH)
    END DO
    CALL WRITE_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP,HCOMMENT=YCOMMENT)
  END DO
  DEALLOCATE(ZWORK)
ENDIF
!
!-------------------------------------------------------------------------------
!
!*       5.  Time
!            ----
!
YRECFM='DTCUR'
YCOMMENT='s'
CALL WRITE_SURF(HPROGRAM,YRECFM,TTIME,IRESP,HCOMMENT=YCOMMENT)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITESURF_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITESURF_ISBA_n


