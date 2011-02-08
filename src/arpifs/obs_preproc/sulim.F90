SUBROUTINE SULIM

!**** SUBROUTINE SULIM - SETUP LIMITS

!        D. VASILJEVIC    ECMWF   06/09/1994

!**   PURPOSE
!     -------

!        SETUP LIMITS

!**   INTERFACE
!     ---------

!        CALL SULIM

!        SULIM IS CALLED BY

!**   METHOD
!     ------

!        NECESSARY LIMITS ARE DEFINED.

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning 
!        K. Yessad (Jan 2010): remove useless variables.
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLIM   , ONLY : NSTBSID1 ,NSTBSID2 ,NSTBSID3 ,NSTBSID4 ,NSTBSID5 ,&
 & NFLLIMOP ,RLAT20   ,RP700    ,RP250    ,&
 & RRHLIM   ,RRHTLIM  ,NSTBSID_TERRA, NSTBSID_AQUA 
USE YOMLUN   , ONLY : NULOUT

!-----------------------------------------------------------------------

IMPLICIT NONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SULIM',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

!*       1.       NUMERICAL LIMITS
!                 ----------------

!*          1.1   LAT./LON. LIMITS

RLAT20 =   20._JPRB

!*          1.4   PRESSURE LIMITS

RP700    = 70000._JPRB
RP250    = 25000._JPRB

!*          1.5   SATOB STATION ID. LIMITS

NSTBSID1 = 100
NSTBSID2 = 200
NSTBSID3 = 300
NSTBSID4 = 400
NSTBSID5 = 500
NSTBSID_TERRA = 783       ! TERRA
NSTBSID_AQUA  = 784       ! AQUA

!*          1.6   FLAG LIMITS (OBSPROC USE ONLY)

NFLLIMOP(1)=   1
NFLLIMOP(2)=   2
NFLLIMOP(3)=   3

!*          1.7   RELATIVE HUMIDITY LIMITS

RRHLIM  =   0.2_JPRB
RRHTLIM = 233._JPRB

!*
!-----------------------------------------------------------------------

!        2.       SETUP DONE
!                 ----------

WRITE(NULOUT,'(''0NUMERICAL LIMITS SETUP'')')

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SULIM',1,ZHOOK_HANDLE)
END SUBROUTINE SULIM
