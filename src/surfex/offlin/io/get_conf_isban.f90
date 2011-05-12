!######spl
MODULE MODI_GET_CONF_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!################
!
!
INTERFACE
!
      SUBROUTINE GET_CONF_ISBA_n (OTRIP,OFLOOD,HGRID,KDIMTAB)
!
!
!*      0.1    declarations of arguments
!
LOGICAL,           INTENT(OUT)           :: OTRIP
LOGICAL,           INTENT(OUT)           :: OFLOOD
CHARACTER(LEN=10), INTENT(OUT), OPTIONAL :: HGRID
INTEGER,           INTENT(OUT), OPTIONAL :: KDIMTAB
!
END SUBROUTINE GET_CONF_ISBA_n
!
!
END INTERFACE
!
!
END MODULE MODI_GET_CONF_ISBA_n
!
!######spl
SUBROUTINE GET_CONF_ISBA_n(OTRIP,OFLOOD,HGRID,KDIMTAB)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###############################################
!
!!**** *GET_CONF_ISBA_n* get the ISBA options configuration
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    B. Decharme         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    05/2008
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DIAG_EVAP_ISBA_n, ONLY : LSURF_BUDGETC
USE MODD_ISBA_n,           ONLY : LTRIP, LFLOOD
USE MODD_ISBA_GRID_n,      ONLY : CGRID
USE MODD_SGH_PAR,          ONLY : NDIMTAB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
LOGICAL,           INTENT(OUT)           :: OTRIP
LOGICAL,           INTENT(OUT)           :: OFLOOD
CHARACTER(LEN=10), INTENT(OUT), OPTIONAL :: HGRID
INTEGER,           INTENT(OUT), OPTIONAL :: KDIMTAB
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_CONF_ISBA_N',0,ZHOOK_HANDLE)
OTRIP = LTRIP
!
OFLOOD = LFLOOD
!
IF(PRESENT(HGRID)) HGRID = CGRID
!
IF(PRESENT(KDIMTAB)) KDIMTAB = NDIMTAB
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_CONF_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_CONF_ISBA_n
