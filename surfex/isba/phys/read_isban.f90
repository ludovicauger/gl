!     ##########################
      MODULE MODI_READ_ISBA_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE READ_ISBA_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_ISBA_n
!
END INTERFACE
END MODULE MODI_READ_ISBA_n
!
!     ##################################
      SUBROUTINE READ_ISBA_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################################
!
!!****  *READ_ISBA_n* - routine to initialise ISBA variables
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
!!
!!      READ_SURF for general reading : 08/2003 (S.Malardel)
!!      B. Decharme  2008    : Floodplains
!!      B. Decharme  01/2009 : Optional Arpege deep soil temperature read
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_CO2V_PAR,       ONLY : XANFMINIT, XCONDCTMIN
USE MODD_ISBA_n,         ONLY : NGROUND_LAYER, NPATCH, CPHOTO,CISBA,&
                                XTG, XWG, XWGI, XWR, XLAI, TSNOW,   &
                                XRESA, XANFM, XAN, XLE, XANDAY,     &
                                XRESPBSTR, XRESPBSTR2,              &
                                XBIOMASSTR2_LAST,XBIOMASSTR2,       &
                                XBIOMASS_LAST,XBIOMASSTR_LAST,      &
                                LFLOOD, XZ0_FLOOD, LTEMP_ARP,       &
                                NTEMPLAYER_ARP
!                                
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_SNOW_PAR,       ONLY : XZ0SN
!
USE MODI_READ_SURF
!
USE MODI_READ_GR_SNOW
!
!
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
INTEGER           :: ILU          ! 1D physical dimension
!
INTEGER           :: IRESP          ! Error code after redding
!
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
CHARACTER(LEN=4)  :: YLVL
!
REAL, DIMENSION(:,:),ALLOCATABLE  :: ZWORK      ! 2D array to write data in file
!
INTEGER :: IWORK   ! Work integer
!
INTEGER :: JLAYER  ! loop counter on layers
!
!-------------------------------------------------------------------------------
!
!
!* 1D physical dimension
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_ISBA_N',0,ZHOOK_HANDLE)
YRECFM='SIZE_NATURE'
CALL GET_TYPE_DIM_n('NATURE',ILU)
!
!
!*       2.     Prognostic fields:
!               -----------------
!
ALLOCATE(ZWORK(ILU,NPATCH))
!* soil temperatures
!
IF(LTEMP_ARP)THEN
  IWORK=NTEMPLAYER_ARP
ELSE
  IWORK=NGROUND_LAYER
ENDIF
!
ALLOCATE(XTG(ILU,IWORK,NPATCH))
!
DO JLAYER=1,IWORK
  WRITE(YLVL,'(I4)') JLAYER
  YRECFM='TG'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  CALL READ_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP)
  XTG(:,JLAYER,:)=ZWORK
END DO
!
!
!* soil liquid water content
!
ALLOCATE(XWG(ILU,NGROUND_LAYER,NPATCH))
!
DO JLAYER=1,NGROUND_LAYER
  WRITE(YLVL,'(I4)') JLAYER
  YRECFM='WG'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  CALL READ_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP)
  XWG(:,JLAYER,:)=ZWORK
END DO
!
!* soil ice water content
!
ALLOCATE(XWGI(ILU,NGROUND_LAYER,NPATCH))
!
DO JLAYER=1,NGROUND_LAYER
  WRITE(YLVL,'(I4)') JLAYER
  YRECFM='WGI'//ADJUSTL(YLVL(:LEN_TRIM(YLVL)))
  CALL READ_SURF(HPROGRAM,YRECFM,ZWORK(:,:),IRESP)
  XWGI(:,JLAYER,:)=ZWORK
END DO
!
DEALLOCATE(ZWORK)
!
!* water intercepted on leaves
!
ALLOCATE(XWR(ILU,NPATCH))
!
YRECFM = 'WR'
CALL READ_SURF(HPROGRAM,YRECFM,XWR(:,:),IRESP)
!
!* roughness length of Flood water
!
IF(LFLOOD)THEN
  ALLOCATE(XZ0_FLOOD(ILU,NPATCH))
  YRECFM = 'Z0_FLOOD'
  CALL READ_SURF(HPROGRAM,YRECFM,XZ0_FLOOD(:,:),IRESP)
ENDIF
!
!* Leaf Area Index
!
IF (CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
  YRECFM = 'LAI'
CALL READ_SURF(HPROGRAM,YRECFM,XLAI(:,:),IRESP)
END IF
!
!* snow mantel
!
CALL READ_GR_SNOW(HPROGRAM,'VEG',ILU,NPATCH,TSNOW  )
!
!-------------------------------------------------------------------------------
!
!*       4.  Semi-prognostic variables
!            -------------------------
!
ALLOCATE(XRESA(ILU,NPATCH))
ALLOCATE(XLE  (ILU,NPATCH))
IF (CPHOTO/='NON') THEN
  ALLOCATE(XANFM  (ILU,NPATCH))
  ALLOCATE(XAN    (ILU,NPATCH))
  ALLOCATE(XANDAY (ILU,NPATCH))
END IF
!
IF(CPHOTO=='NIT') THEN
  ALLOCATE(XRESPBSTR        (ILU,NPATCH))
  ALLOCATE(XRESPBSTR2       (ILU,NPATCH))
  ALLOCATE(XBIOMASSTR2_LAST (ILU,NPATCH))
  ALLOCATE(XBIOMASSTR2      (ILU,NPATCH))
  ALLOCATE(XBIOMASS_LAST    (ILU,NPATCH))
  ALLOCATE(XBIOMASSTR_LAST  (ILU,NPATCH))
END IF
!
!
!* aerodynamical resistance
!
!
YRECFM = 'RESA'
XRESA(:,:) = 100.
CALL READ_SURF(HPROGRAM,YRECFM,XRESA(:,:),IRESP)
!
XLE(:,:) = XUNDEF
!
!* ISBA-AGS variables
!
IF (CPHOTO/='NON') THEN
  YRECFM = 'AN'
  XAN(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XAN(:,:),IRESP)
  !
  YRECFM = 'ANDAY'
  XANDAY(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XANDAY(:,:),IRESP)
  !
  YRECFM = 'ANFM'
  XANFM(:,:) = XANFMINIT
  CALL READ_SURF(HPROGRAM,YRECFM,XANFM(:,:),IRESP)
  !
  YRECFM = 'LE_AGS'
  XLE(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XLE(:,:),IRESP)
END IF
!
IF (CPHOTO=='NIT') THEN
  !
  YRECFM = 'RESPBSTR'
  XRESPBSTR(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XRESPBSTR(:,:),IRESP)
  !
  YRECFM = 'RESPBSTR2'
  XRESPBSTR2(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XRESPBSTR2(:,:),IRESP)
  !
  YRECFM = 'BIOMASSTR2'
  XBIOMASSTR2(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XBIOMASSTR2(:,:),IRESP)
  !
  YRECFM = 'BIOMASSTR2_L'
  XBIOMASSTR2_LAST(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XBIOMASSTR2_LAST(:,:),IRESP)
  !
  YRECFM = 'BIOMASS_LAST'
  XBIOMASS_LAST(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XBIOMASS_LAST(:,:),IRESP)
  !
  YRECFM = 'BIOMASSTR_L'
  XBIOMASSTR_LAST(:,:) = 0.
  CALL READ_SURF(HPROGRAM,YRECFM,XBIOMASSTR_LAST(:,:),IRESP)
  !
ENDIF
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_ISBA_n


