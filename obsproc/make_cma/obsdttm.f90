      SUBROUTINE OBSDTTM(KY,KM,KD,KH,KMI,KS,
     &                   KDATE,KTIME)

!**** SUBROUTINE OBSDTTM - DATE/TIME OF AN OBSERVATION

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        DEFINE THE OBSERVATION'S DATE/TIME

!**   INTERFACE
!     ---------

!         CALL OBSDTTM(KY,KM,KD,KH,KMIN,KS,
!                      KDATE,KTIME)
!     WHERE:
!           KY      = YEAR
!           KM      = MONTH
!           KD      = DAY
!           KH      = HOUR
!           KMIN    = MINUTE
!           KS      = SECONDE
!           KDATE   = DATE
!           KTIME   = SYNOPTIC TIME

!        OBSDTTM IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        DATE (YYYYMMDD) AND TIME (HHMMSS) ARE CONSTRUCTED.


!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMLIM   , ONLY : NCENYEAL
      USE YOMNUMC  , ONLY : NMDI     ,NCURCEN  ,NNEXCEN
      USE YOMCMHDR , ONLY : NYYOFF   ,NMMOFF   ,NDDOFF   ,NHHOFF   ,
     &            NMIOFF   ,NSSOFF
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

!*       1.             SYNOPTIC DATE/TIME AND EXACT TIME
!                       ---------------------------------


!*          1.1         DATE


!*          1.1.1       OFFSET YEAR

      IYEAR = NMDI
      IF(KY.NE.NMDI)          THEN

!*          1.1.1.1     YEAR IS EXPECTED AS 4 DIGIT NUMBER, IF NOT
!                       FOR YEAR SMALER THEN NCENYEAL(=25) 2000
!                       ADDED, ATHERWISE 1900 IS ADDED

        IF(KY.LT.1000)          THEN
          IF(KY.LT.NCENYEAL)            THEN
            IY = NNEXCEN + KY
          ELSE
            IY = NCURCEN + KY
          ENDIF
          WRITE(NOUT,'(''0OBSDTTM; YEAR: '',I10,
     &                 '' HAS BEEN CONVERTED INTO: '',I10)') KY,IY
        ELSE
          IY  = KY
        ENDIF
        IYEAR = IY * NYYOFF
      ENDIF

!*          1.1.2       OFFSET MONTH

      IMONT = NMDI
      IF(KM.NE.NMDI)          THEN
        IMONT = KM * NMMOFF
      ENDIF

!*          1.1.3       OFFSET DAY

      IDAY  = NMDI
      IF(KM.NE.NMDI)          THEN
        IDAY  = KD * NDDOFF
      ENDIF

!*          1.1.4       FORM DATE

      IF(IYEAR.EQ.NMDI.OR.
     &   IMONT.EQ.NMDI.OR.
     &   IDAY .EQ.NMDI    )              THEN
        KDATE = NMDI
      ELSE
        KDATE = IYEAR + IMONT + IDAY
      ENDIF

!*          1.2         EXACT TIME


!*          1.2.1       OFFSET HOUR

      IHOUR = NMDI
      IF(KH.NE.NMDI)          THEN
        IHOUR = KH * NHHOFF
      ENDIF

!*          1.2.2       OFFSET MINUTE

      IMIN  = NMDI
      IF(KMI.NE.NMDI)         THEN
        IMIN  = KMI * NMIOFF
      ENDIF

!*          1.2.3       OFFSET SECONDE

      IF(KS.NE.NMDI)        THEN
        ISS   = KS * NSSOFF
      ELSE
        ISS   = 0
      ENDIF

!*          1.2.4       FORM TIME

      IF(IHOUR.EQ.NMDI.OR.
     &   IMIN .EQ.NMDI    )            THEN
        KTIME = NMDI
      ELSE
        KTIME = IHOUR + IMIN + ISS
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE OBSDTTM
