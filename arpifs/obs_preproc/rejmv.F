      SUBROUTINE REJMV(KCURPO,KOBTYP,KCMONM)

!**** SUBROUTINE REJMV - REJECT A MOVING PLATFORM REPORT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        REJECT A MOVING PLATFORM REPORT IF IT BELONGS TO THE CURRENT
!     OBSERVATION SET.

!*    INTERFACE
!     ---------

!     ***CALL REJMV(KCURPO,KOBTYP,KCMONM)
!     WHERE KCURPO = POINTER TO CURRENT REPORT IN ROBSAR
!           KOBTYP = OBSERVATION TYPE
!           KCMONM = UNIQUE SEQUENCE NUMBER OF REFERENCE REPORT

!        REJMV IS CALLED BY SUBROUTINES REDGL AND THIAIR

!     METHOD
!     ------

!**   EXTERNALS
!     ---------

!        CHRSTA - CHANGE REPORT STATUS
!        CHREVE - CHANGE REPORT EVENT

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMONM   ,NCMOTP
      USE YOMLUN   , ONLY : NULERR
      USE YOMNMEV  , ONLY : NR1EVENT

      IMPLICIT LOGICAL(L)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!*       1.       REJECT A REPORT IF IT BELONGS TO NODE
!                 -------------------------------------

!*          1.1   OBSERVATION TYPE

      IOBTYP = INTREA(ROBSAR(KCURPO+NCMOTP))
      IF(IOBTYP.NE.KOBTYP) GOTO 140

!*          1.2   UNIQUE SEQUENCE NUMBER

      ICMONM = INTREA(ROBSAR(KCURPO+NCMONM))
      IF(ICMONM.NE.KCMONM) GOTO 140

!*          1.3    CHANGE REPORT STATUS AND EVENT

      IRLN = INTREA(ROBSAR(KCURPO+NCMRLN))
      CALL CHRSTA(ROBSAR(KCURPO+1),IRLN,  '  REJECT')
      CALL CHREVE(ROBSAR(KCURPO+1),IRLN,NR1EVENT(10))
      GOTO 2

!*          1.4    SOMETHING IS BADLY WRONG

 140  CONTINUE
      WRITE(NULERR,'('' * ERROR IN REJMV: '',
     &      4(1X,I8))') IOBTYP,KOBTYP,ICMONM,KCMONM
      CALL ABOR1('REJMV: SOMETHING IS BADLY WRONG')
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
 2    CONTINUE
      RETURN
      END SUBROUTINE REJMV

