!     #############################
      MODULE MODI_READ_PREP_TEB_SNOW
!     #############################
INTERFACE
      SUBROUTINE READ_PREP_TEB_SNOW(HPROGRAM,HSNOW_ROOF,HSNOW_ROAD)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM   ! program calling TEB
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW_ROOF ! snow scheme for roofs
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW_ROAD ! snow scheme for roads
!
END SUBROUTINE READ_PREP_TEB_SNOW
!
END INTERFACE
END MODULE MODI_READ_PREP_TEB_SNOW
!
!     #######################################################
      SUBROUTINE READ_PREP_TEB_SNOW(HPROGRAM,HSNOW_ROOF,HSNOW_ROAD)
!     #######################################################
!
!!****  *READ_PREP_TEB_SNOW* - routine to read the configuration for snow
!!                              in TEB fields preparation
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
!!	A. Lemonsu  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2007 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODN_PREP_TEB_SNOW
USE MODD_READ_NAMELIST, ONLY : LNAM_READ
!
USE MODE_POS_SURF
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODD_CSTS,     ONLY : XTT
USE MODD_SNOW_PAR, ONLY : XANSMIN, XRHOSMAX
USE MODD_PREP_TEB, ONLY : XWSNOW_ROOF, XTSNOW_ROOF, XRSNOW_ROOF, XASNOW_ROOF, &
                           XWSNOW_ROAD, XTSNOW_ROAD, XRSNOW_ROAD, XASNOW_ROAD 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling TEB
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW_ROOF ! snow scheme for roofs
CHARACTER(LEN=3),  INTENT(OUT) :: HSNOW_ROAD ! snow scheme for roads

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! output file logical unit
INTEGER           :: ILUNAM         ! namelist file logical unit
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
NAMELIST/NAM_PREP_TEB_SNOW/CSNOW_ROOF , CSNOW_ROAD,   XWSNOW_ROOF,  XTSNOW_ROOF, XRSNOW_ROOF, &
                            XASNOW_ROOF, XWSNOW_ROAD, XTSNOW_ROAD, XRSNOW_ROAD, XASNOW_ROAD 
!-------------------------------------------------------------------------------
!
!* default
!  -------
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_TEB_SNOW:READ_PREP_TEB_SNOW',0,ZHOOK_HANDLE)

IF (LNAM_READ) THEN
 !
 CSNOW_ROOF = '1-L'
 CSNOW_ROAD = '1-L'
 !
 XWSNOW_ROOF = 0.
 XTSNOW_ROOF = XTT
 XRSNOW_ROOF = XRHOSMAX
 XASNOW_ROOF = XANSMIN
 !
 XWSNOW_ROAD = 0.
 XTSNOW_ROAD = XTT
 XRSNOW_ROAD = XRHOSMAX
 XASNOW_ROAD = XANSMIN
 !
 CALL GET_LUOUT(HPROGRAM,ILUOUT)
 CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
 !
 !* reading of namelist
 !  -------------------
 !
 !
 CALL POSNAM(ILUNAM,'NAM_PREP_TEB_SNOW',GFOUND,ILUOUT)
 IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_TEB_SNOW)
 !
 CALL TEST_NAM_VAR_SURF(ILUOUT,'CSNOW_ROOF',CSNOW_ROOF,'1-L')
 CALL TEST_NAM_VAR_SURF(ILUOUT,'CSNOW_ROAD',CSNOW_ROAD,'1-L')
 !
 CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
 !
ENDIF
!
HSNOW_ROOF = CSNOW_ROOF
HSNOW_ROAD = CSNOW_ROAD
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MODI_READ_PREP_TEB_SNOW:READ_PREP_TEB_SNOW',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_PREP_TEB_SNOW
