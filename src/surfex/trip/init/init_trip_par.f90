!########################
MODULE MODI_INIT_TRIP_PAR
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
END SUBROUTINE INIT_TRIP_PAR












