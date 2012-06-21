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
!           KTMANA  = ANALYSIS TIME

!        MODDTTM IS CALLED BY SUBROUTINES BUFRDDR

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        IYMD2CD - CONVERT DATE FROM YYMMDD TO CENTURY DAY (NEW ECLIB)
!        ICD2YMD - CONVERT CENTURY DAY TO DATE FROM YYMMDD (NEW ECLIB)

!-----------------------------------------------------------------------



#include "implic.h"

!-----------------------------------------------------------------------

!*       1.             MODIFY ANALYSIS DATE/TIME
!                       -------------------------

      IRET    = 0
      ICENDAY = IYMD2CD(KDTANA,IRET)
      IF(IRET.NE.0)    THEN
        CALL ENDRUN
      ENDIF

!*          1.1         CHECK TIME

 110  CONTINUE
      IF(KTMANA.GE.240000)     THEN
        KTMANA = KTMANA - 240000
        ICENDAY= ICENDAY + 1
        IRET    = 0
        KDTANA = ICD2YMD(ICENDAY,IRET)
        IF(IRET.NE.0)    THEN
          CALL ENDRUN
        ENDIF
        GO TO 110
      ENDIF

!*          1.2         RETURN

      RETURN
      END SUBROUTINE MODDTTM

