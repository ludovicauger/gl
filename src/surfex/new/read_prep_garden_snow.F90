!     #############################
      MODULE MODI_READ_PREP_GARDEN_SNOW
!     #############################
INTERFACE
      SUBROUTINE READ_PREP_GARDEN_SNOW(HPROGRAM,HSNOW,KSNOW_LAYER)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW    ! snow scheme
INTEGER, INTENT(OUT)           :: KSNOW_LAYER  ! number of snow layers
!
END SUBROUTINE READ_PREP_GARDEN_SNOW
!
END INTERFACE
END MODULE MODI_READ_PREP_GARDEN_SNOW
!
!     #######################################################
      SUBROUTINE READ_PREP_GARDEN_SNOW(HPROGRAM,HSNOW,KSNOW_LAYER)
!     #######################################################
!
!!****  *READ_PREP_GARDEN_SNOW* - routine to read the configuration for snow
!!                              in ISBA fields preparation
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
!!      Original    01/2004 
!!     A. Bogatchev 09/2005 EBA snow option
!!     V. Vionnet   06/2008 - Flag for snow metamorphism
!                           - Preparation of uniform snow fields : density, temperture,albedo,grain types
!!                          - Flag to avtivate new maximal liquid water holding capacity : formulation used by Crocus
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODN_PREP_GARDEN_SNOW
USE MODN_PREP_ISBA_SNOW, ONLY : LSWEMAX, XSWEMAX
USE MODD_READ_NAMELIST, ONLY : LNAM_READ
!
USE MODE_POS_SURF
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODD_PREP_TEB_GARDEN, ONLY : XWSNOW, XTSNOW, XRSNOW, XASNOW
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW    ! snow scheme
INTEGER, INTENT(OUT)           :: KSNOW_LAYER  ! number of snow layers
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! output file logical unit
INTEGER           :: ILUNAM         ! namelist file logical unit
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
NAMELIST/NAM_PREP_GARDEN_SNOW/CSNOW, NSNOW_LAYER, XWSNOW, XTSNOW, XRSNOW, XASNOW
NAMELIST/NAM_PREP_ISBA_SNOW/CSNOW, NSNOW_LAYER, XWSNOW, XTSNOW, XRSNOW, XASNOW,LSWEMAX,XSWEMAX
!-------------------------------------------------------------------------------
!* default
!  -------
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_GARDEN_SNOW:READ_PREP_GARDEN_SNOW',0,ZHOOK_HANDLE)

IF (LNAM_READ) THEN
 !
 CSNOW = 'D95'
 NSNOW_LAYER = 1
 LSWEMAX=.FALSE.
 XSWEMAX=500.
 !
 CALL GET_LUOUT(HPROGRAM,ILUOUT)
 CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
 !
 !* reading of namelist
 !  -------------------
 !
 !* default can be provided by ISBA scheme variables
 CALL POSNAM(ILUNAM,'NAM_PREP_ISBA_SNOW',GFOUND,ILUOUT)
 IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_ISBA_SNOW)
 !
 CALL TEST_NAM_VAR_SURF(ILUOUT,'CSNOW',CSNOW,'D95','3-L','EBA','CRO','NON')
 !
 !* It is erased by GARDEN namelist if specified
 CALL POSNAM(ILUNAM,'NAM_PREP_GARDEN_SNOW',GFOUND,ILUOUT)
 IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_GARDEN_SNOW)
 !crocus can't be used in garden if not used in isba scheme
 CALL TEST_NAM_VAR_SURF(ILUOUT,'CSNOW',CSNOW,'D95','3-L','EBA','NON')
 !
 IF (CSNOW=='NON') NSNOW_LAYER = 0
 !
 IF (CSNOW=='D95' .OR. CSNOW=='EBA') NSNOW_LAYER = 1
 ! not more than 3 layers for snow in garden
 IF ((CSNOW=='3-L' .OR. CSNOW=='CRO') .AND. NSNOW_LAYER<=2) NSNOW_LAYER = 3
 !
 CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
ENDIF
!
HSNOW = CSNOW
!
KSNOW_LAYER = NSNOW_LAYER
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_GARDEN_SNOW:READ_PREP_GARDEN_SNOW',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_PREP_GARDEN_SNOW

