      SUBROUTINE RDBFLR(KCURPO,KRDBMX
     &                 ,KFRLAT,KFRLON,KFRDAT,KFRTIM,KFRALT)

!**** SUBROUTINE RDBFLR - GET THE (MAXIMUM) RDB-FLAG FOR REPORT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET THE (MAXIMUM) RDB-FLAG FOR REPORT

!**   INTERFACE
!     ---------

!     ***CALL*RDBFLR(KCURPO,KRDBMX
!                   ,KFRLAT,KFRLON,KFRDAT,KFRTIM,KFRALT)
!     WHERE KCURPO = POINTER TO THE CURRENT REPORT
!           KRDBMX = MAXIMUM RDB-FLAG FOR REPORT
!           KFRLAT = LATITUDE RDB-FLAG
!           KFRLON = LONGITUDE RDB-FLAG
!           KFRDAT = DATE RDB-FLAG
!           KFRTIM = TIME RDB-FLAG
!           KFRALT = ALTITUDE RDB-FLAG

!        RDBFLR IS CALLED BY SUBROUTINE FLGTST

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMRFL   ,NLTFLBP  ,NLNFLBP  ,NDTFLBP  ,
     &            NTMFLBP  ,NALFLBP  ,NFLGBP   ,NFLGOC

      IMPLICIT LOGICAL(L)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

      KRDBMX = 0
!*
!     ------------------------------------------------------------------

!        2.       EXTRACT THE RDB-FLAG OF THE REPORT
!                 ----------------------------------
!*
!           2.1   GET THE RDB-FLAG WORD

      ICMRFL = INTREA(ROBSAR(KCURPO+NCMRFL))
!*
!           2.2   LATITUDE RDB-FLAG

      KFRLAT = IBITS(ICMRFL,NLTFLBP+NFLGBP,NFLGOC)
      IF(KFRLAT.GT.KRDBMX) KRDBMX = KFRLAT
!*
!           2.3   LONGITUDE RDB-FLAG

      KFRLON = IBITS(ICMRFL,NLNFLBP+NFLGBP,NFLGOC)
      IF(KFRLON.GT.KRDBMX) KRDBMX = KFRLON
!*
!           2.4   DATE RDB-FLAG

      KFRDAT = IBITS(ICMRFL,NDTFLBP+NFLGBP,NFLGOC)
      IF(KFRDAT.GT.KRDBMX) KRDBMX = KFRDAT
!*
!           2.5   TIME RDB-FLAG

      KFRTIM = IBITS(ICMRFL,NTMFLBP+NFLGBP,NFLGOC)
      IF(KFRTIM.GT.KRDBMX) KRDBMX = KFRTIM
!*
!           2.6   ALTITUDE RDB-FLAG

      KFRALT = IBITS(ICMRFL,NALFLBP+NFLGBP,NFLGOC)
      IF(KFRALT.GT.KRDBMX) KRDBMX = KFRALT
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE RDBFLR
