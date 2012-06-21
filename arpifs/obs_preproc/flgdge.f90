      SUBROUTINE FLGDGE(PREPORT,KRLN,KSQN,CDFLAG,KFLAG)

!**** SUBROUTINE FLGDGE - GET DESIRED DATUM FLAG

!          HEIKKI JARVINEN   ECMWF          15/NOV/1995

!*    PURPOSE
!     -------

!        GET DESIRED DATUM FLAG (FINAL/F.G./DEPAR/VAR Q.C./BLACKLIST)

!**   INTERFACE
!     ---------

!     ***CALL FLGDGE(PREPORT,KRLN,KSQN,CDFLAG,KFLAG)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           CDFLAG  = NAME OF THE DESIRED FLAG
!           KFLAG   = VALUE OF THAT FLAG

!        FLGDGE IS CALLED BY VARIOUS SUBROUTINES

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


      REAL PREPORT(KRLN)
      CHARACTER(LEN=5) CDFLAG

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   POINTERS

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))

!*          1.2   FOR EXTENDED CMA

      IF(KSQN.LE.INLV) THEN
        IPOS = IHLN + (KSQN-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDIF

!*          1.3   FOR COMPRESSED CMA

      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDDO

!*          1.4   SOMETHING IS WRONG

      CALL ABOR1(' FLGDGE : SEQUENCE NUMBER NOT FOUND ')
!*
!     ------------------------------------------------------------------

!        2.       GET DESIRED DATUM FLAG
!                 ----------------------

!*          2.0   INTIALIZE

 2    CONTINUE
      ICMFLG = INTREA(PREPORT(IPOS+NCMFLG))
      KFLAG  = NDFLMN

!*          2.1   FINAL FLAG

      IF(CDFLAG.EQ.'FINAL') THEN
        KFLAG = IBITS(ICMFLG, NCMAFFBP, NCMAFFOC)

!*          2.2   FIRST GUESS FLAG

      ELSEIF(CDFLAG.EQ.'FIRST') THEN
        KFLAG = IBITS(ICMFLG, NCMAGFBP, NCMAGFOC)

!*          2.3   DEPARTURE FLAG

      ELSEIF(CDFLAG.EQ.'DEPAR') THEN
        KFLAG = IBITS(ICMFLG, NCMADFBP, NCMADFOC)

!*          2.4   VARIATIONAL QUALITY CONTROL FLAG

      ELSEIF(CDFLAG.EQ.'VARQC') THEN
        KFLAG = IBITS(ICMFLG, NCMAVFBP, NCMAVFOC)

!*          2.5   BLACKLIST FLAG

      ELSEIF(CDFLAG.EQ.'BLACK') THEN
        KFLAG = IBITS(ICMFLG, NCMABFBP, NCMABFOC)

!*          2.6   SOMETHING IS NOT QUITE RIGHT

      ELSE
        WRITE(NULERR,'('' *** UNKNOWN KEYWORD '', A)') CDFLAG
        WRITE(NULERR,'(''     - TRY :   '')')
        WRITE(NULERR,'(''       FINAL/FIRST/DEPAR/VARQC/BLACK '')')
        CALL ABOR1('FLGDGE:UNKNOWN KEYWORD')
      ENDIF

!*          2.7   TEST THE FLAG VALUE

      IF(KFLAG.LT.NDFLMN .OR. KFLAG.GT.NDFLMX) THEN
        WRITE(NULERR,'('' *** DATUM FLAG OUT OF RANGE '',I4)') KFLAG
        CALL ABOR1('FLGDGE:DATUM FLAG OUT OF RANGE')
      ENDIF
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                  ------
      RETURN
      END SUBROUTINE FLGDGE

