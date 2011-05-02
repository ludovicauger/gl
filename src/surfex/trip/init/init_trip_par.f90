!########################
MODULE MODI_INIT_TRIP_PAR
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!########################
!
INTERFACE
!
SUBROUTINE INIT_TRIP_PAR
END SUBROUTINE INIT_TRIP_PAR
!
END INTERFACE
!
END MODULE MODI_INIT_TRIP_PAR
!
!
!
!     ########################
      SUBROUTINE INIT_TRIP_PAR 
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################
!
!
!!****  *INIT_TRIP_PAR* - Initialization of TRIP parameters
!!
!!    PURPOSE
!!    -------
!       The purpose of this routine is to specify  the 
!     parameters related to the TRIP RRM. 
!
!!
!!      
!!
!!    AUTHOR
!!    ------
!!	B. Decharme   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original  22/05/08
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TRIP_PAR
!
IMPLICIT NONE
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_TRIP_PAR',0,ZHOOK_HANDLE)
XTRIP_UNDEF = 1.0E20
NTRIPTAB    = 500
!
XRATMED = 1.4
XM_EXP  = 2.0/3.0
XCVEL   = 0.5
!
XRHOLW_T    = 1000.0
XDAY_T      = 86400.0
XSEA_T      = 135.3E12
XYEAR_T     = 365.0
!
XRAD_T      = 6371229.
XPI_T       = 2.*ASIN(1.)
!
XLV_T       = 2.5008E+6
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_TRIP_PAR',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_TRIP_PAR












