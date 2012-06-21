SUBROUTINE SUCMAD2P

!**** SUBROUTINE SUCMAD2P - CMA SECOND DDR PACKD INFO. FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET CMA SECOND DDR PACKD INFO. FORMAT

!**   INTERFACE
!     ---------

!        CALL SUCMAD2P

!        SUCMAD2P IS CALLED BY SUCMAD2

!**   METHOD
!     ------

!        CMA SECOND DDR PACKD INFO. FORMAT IS SET.

!**   EXTERNALS
!     ---------

!        NONE

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------

!*

!        1.       BIT MAP INDICATING ADDITIONAL DEPARTURES SAVED
!                 ----------------------------------------------
!                 IT IS A POSITION OF A BIT IN A SEQUENCE WHICH
!                 TELLS IF A DEPARTURE FROM THAT SIMULATION IS SAVED

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
RETURN
END SUBROUTINE SUCMAD2P
