      SUBROUTINE MODDTTM(KDTANA,KTMANA)

!**** SUBROUTINE MODDTTM - MODIFY ANALYSIS DATE AND TIME

!        D. VASILJEVIC   ECMWF    24/3/93

!     PURPOSE
!     -------

!        MODIFY DATE AND TIME

!**   INTERFACE
!     ---------

!        CALL SUBROUTINE MODDTTM(KDTANA,KTMANA)

!     WHERE KDTANA  = ANALYSIS DATE
!           KTMANA  = ANALYSIS DATE

!        MODDTTM IS CALLED BY SUBROUTINES BUFRDDR

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        IYMD2C  - CONVERT DATE FROM YYMMDD TO CENTURY DAY (ECLIB)
!        I2CYMD  - CONVERT CENTURY DAY TO DATE FROM YYMMDD (ECLIB)

!-----------------------------------------------------------------------



#include "implic.h"

!-----------------------------------------------------------------------

!*       1.             MODIFY ANALYSIS DATE/TIME
!                       -------------------------

      ICENDAY = IYMD2C(KDTANA)

!*          1.1         CHECK TIME

 110  CONTINUE
      IF(KTMANA.GE.240000)     THEN
        KTMANA = KTMANA - 240000
        ICENDAY= ICENDAY + 1
        KDTANA = IC2YMD(ICENDAY)
        GO TO 110
      ENDIF

!*          1.2         RETURN

      RETURN
      END SUBROUTINE MODDTTM

