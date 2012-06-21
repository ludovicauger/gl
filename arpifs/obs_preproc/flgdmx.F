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

!*          1.1   POINTERS

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))
      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 100
      ENDDO
      CALL ABOR1(' FLGDMX : SEQUENCE NUMBER NOT FOUND ')
 100  ICMFLG  = INTREA(PREPORT(IPOS+NCMFLG))

!*          1.2   VALUES

      KMXVAL = NDFLMN
      KFLAGS(:) = 0
!*
!     ------------------------------------------------------------------

!        2.       FIND THE MAXIMUM DATUM FLAGS
!                 ----------------------------

!*          2.1   FINAL FLAG

      IFLAG = IBITS(ICMFLG, NCMAFFBP, NCMAFFOC)
      IF(IFLAG.GT.KMXVAL) KMXVAL = IFLAG
      KFLAGS(1) = IFLAG

!*          2.2   FIRST GUESS FLAG

      IFLAG = IBITS(ICMFLG, NCMAGFBP, NCMAGFOC)
      IF(IFLAG.GT.KMXVAL) KMXVAL = IFLAG
      KFLAGS(2) = IFLAG

!*          2.3   DEPARTURE FLAG

      IFLAG = IBITS(ICMFLG, NCMADFBP, NCMADFOC)
      IF(IFLAG.GT.KMXVAL) KMXVAL = IFLAG
      KFLAGS(3) = IFLAG

!*          2.4   VARIATIONAL QUALITY CONTROL FLAG

      IFLAG = IBITS(ICMFLG, NCMAVFBP, NCMAVFOC)
      IF(IFLAG.GT.KMXVAL) KMXVAL = IFLAG
      KFLAGS(4) = IFLAG

!*          2.5   BLACKLIST FLAG

      IFLAG = IBITS(ICMFLG, NCMABFBP, NCMABFOC)
      IF(IFLAG.GT.KMXVAL) KMXVAL = IFLAG
      KFLAGS(5) = IFLAG

!*          2.6   SOMETHING IS NOT QUITE RIGHT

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
