SUBROUTINE SUEIOS

!**** *SUEIOS* - ROUTINE TO SET UP FOR USING WORK FILES
!                for ALADIN,called after SUIOS
!     Purpose.   TO SET UP COMMMON BLOCK YEMIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON LATERAL
!                BOUNDARY WORK FILES. OPENS WORK FILES.

!**   Interface.
!     ----------
!        *CALL* *SUEIOS*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMONS YEMIOS and YEMIOSC
!        --------------------

!     Method.
!     -------

!     Externals.      NONE
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        V. Ducrocq    *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-03
!        95-02-22 : R. Bubnova : some preparation for NH work-file
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMIOS   , ONLY : NPCKFGN  ,NEXPBGN
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       1.    PARAMETERS UNDER USER CONTROL.
!              ------------------------------

!*       1.1   SET DEFAULT VALUES

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUEIOS',0,ZHOOK_HANDLE)
NPCKFGN = 1
NEXPBGN = 6

!     ------------------------------------------------------------------

!*       2.    LATERAL BOUNDARY
!              -----------------

WRITE(NULOUT,'('' SUEIOS PRINTS '')')
WRITE(NULOUT,'('' NPCKFGN = '',I2,'' NEXPBGN= '',I2)')NPCKFGN,NEXPBGN

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEIOS',1,ZHOOK_HANDLE)
END SUBROUTINE SUEIOS
