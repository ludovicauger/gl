      SUBROUTINE FIXERR(POERR,KAREA,KSQOBTYP,KSQCDTYP,
     &                  PRES1,PRES2,PERROR)

!**** SUBROUTINE FIXERR - OBSERVATION ERROR EVALUATION

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        EVALUATE OBSERVATION ERROR

!**   INTERFACE
!     ---------

!        CALL FIXERR(POERR,KAREA,KSQOBTYP,KSQCDTYP,
!                    PRES1,PRES2,PERROR)

!     WHERE:
!           POERR    = INPUT ARRAY OF OBSERVATION ERRORS
!           KAREA    = AREA
!           KSQOBTYP = OBS. TYPE SQ. NO.
!           KSQCDTYP = CODE TYPE SQ. NO.
!           PRES1    = PRESSURE (VERTICAL REF. 1) TO BE INTERPOL. TO
!           PRES2    = PRESSURE (VERTICAL REF. 2)
!           PERROR   = OUTPUT INTERPOLATED OBSERVATION ERROR

!        FIXERR IS CALLED BY SUBROUTINE OBSERR

!     METHOD
!     ------

!        FOR GIVEN PRESSURE OBS. ERROR IS EVALUATED AT THAT PRESS. BY
!     THE LINEAR INTERPOLATION IN LNP.

!     HISTORY
!     -------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
      USE YOMNUMC  , ONLY : RMDI     ,EPSMAC
      USE YOMOERR  , ONLY : NMXESTLV ,NMXEAREA
      USE YOMLVLY  , ONLY : STPRELV  ,STPRELVL

#include "implic.h"
      REAL
     & POERR(NMXESTLV,NMXEAREA,NMXOCT,NMXOTP)
!*
!-----------------------------------------------------------------------

!        1.       CALCULATE OBSERVATION ERROR
!                 ---------------------------


!*          1.0   ARRAY ADDRESSES

      IA    = KAREA
      IC    = KSQCDTYP
      IO    = KSQOBTYP

!*          1.1   KEEP OBSERVATION ERROR CONSTANT BELOW LOWEST LEVEL

      IF(PRES1.GE.STPRELV(1)) THEN
        PERROR=POERR(1,IA,IC,IO)

!*          1.2   KEEP OBSERVATION ERROR CONSTANT ABOVE HIGHEST ANALYSIS
!                 LEVEL
      ELSEIF (PRES1.LE.STPRELV(NMXESTLV)) THEN
        PERROR=POERR(NMXESTLV,IA,IC,IO)

!*          1.3   FIND NEAREST LEVEL ABOVE OBSERVATION

      ELSE
        ZLNLEV=LOG(PRES1)
        ILEVU=ISRCHFLE(NMXESTLV,STPRELVL,1,ZLNLEV)
        IF(ABS(ZLNLEV-STPRELVL(ILEVU)).LT.EPSMAC) THEN
          PERROR=POERR(ILEVU,IA,IC,IO)

!*          1.4   INTERPOLATE ERROR LINEARLY IN VERTICAL WITH RESPECT TO
!                 LN(P)
        ELSE
          IF(POERR(ILEVU-1,IA,IC,IO).EQ.RMDI.OR.
     &     POERR(ILEVU  ,IA,IC,IO).EQ.RMDI    )       THEN
            PERROR = RMDI
          ELSE
            PERROR=POERR(ILEVU-1,IA,IC,IO)+
     &       (POERR(ILEVU,IA,IC,IO)-POERR(ILEVU-1,IA,IC,IO))/
     &       (STPRELVL(ILEVU)-STPRELVL(ILEVU-1))*
     &       (ZLNLEV-STPRELVL(ILEVU-1))
          ENDIF
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE FIXERR
