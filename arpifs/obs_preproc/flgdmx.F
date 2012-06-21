      SUBROUTINE FLGDMX(PREPORT,KRLN,KSQN,KMXVAL,KFLAGS)

!**** SUBROUTINE FLGDMX - GET THE MAXIMUM DATUM FLAG VALUE

!          HEIKKI JARVINEN   ECMWF          15/NOV/1995

!*    PURPOSE
!     -------

!        GET THE MAXIMUM DATUM FLAG VALUE

!**   INTERFACE
!     ---------

!     ***CALL FLGDMX(PREPORT,KRLN,KSQN,KMXVAL,KFLAGS)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KMXVAL  = VALUE OF THE MAXIMUM FLAG
!           KFLAGS  = VALUES OF ALL (5) FLAGS

!        FLGDMX IS CALLED BY VARIOUS SUBROUTINES

!*    METHOD
!     ------

!        CRACK THE PACKED DATUM FLAG WORD

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMFLG   ,NCMESQN  ,NCMAFFBP ,NCMAFFOC ,
     &            NCMAGFBP ,NCMAGFOC ,NCMADFBP ,NCMADFOC ,NCMAVFBP ,
     &            NCMAVFOC ,NCMABFBP ,NCMABFOC
      USE YOMLUN   , ONLY : NULERR
      USE YOMSCREE , ONLY : NDFLMX   ,NDFLMN

      IMPLICIT LOGICAL(L)


      INTEGER KFLAGS(5)
      REAL PREPORT(KRLN)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   VALUES

      KMXVAL = NDFLMN
      KFLAGS(:) = 0

!*          1.2   POINTERS

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))

!*          1.3   FOR EXTENDED CMA

      IF(KSQN.LE.INLV) THEN
        IPOS = IHLN + (KSQN-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDIF

!*          1.4   FOR COMPRESSED CMA

      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDDO

!*          1.5   SOMETHING IS WRONG

      CALL ABOR1(' FLGDMX : SEQUENCE NUMBER NOT FOUND ')
!*
!     ------------------------------------------------------------------

!        2.       FIND THE MAXIMUM DATUM FLAGS
!                 ----------------------------

!*          2.0   RETRIEVE FLAG WORD

 2    CONTINUE
      ICMFLG  = INTREA(PREPORT(IPOS+NCMFLG))

!*          2.1   FINAL FLAG

      KFLAGS(1) = IBITS(ICMFLG, NCMAFFBP, NCMAFFOC)

!*          2.2   FIRST GUESS FLAG

      KFLAGS(2) = IBITS(ICMFLG, NCMAGFBP, NCMAGFOC)

!*          2.3   DEPARTURE FLAG

      KFLAGS(3) = IBITS(ICMFLG, NCMADFBP, NCMADFOC)

!*          2.4   VARIATIONAL QUALITY CONTROL FLAG

      KFLAGS(4) = IBITS(ICMFLG, NCMAVFBP, NCMAVFOC)

!*          2.5   BLACKLIST FLAG

      KFLAGS(5) = IBITS(ICMFLG, NCMABFBP, NCMABFOC)

!*          2.6   MAXIMUM FLAG VALUE

      KMXVAL = MAXVAL(KFLAGS)

!*          2.7   SOMETHING IS NOT QUITE RIGHT

      IF(KMXVAL.LT.NDFLMN .OR. KMXVAL.GT.NDFLMX) THEN
        WRITE(NULERR,'('' *** MAXIMUM FLAG OUT OF RANGE '')')
        CALL ABOR1('FLGDMX: MAXIMUM FLAG OUT OF RANGE')
      ENDIF
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE FLGDMX
