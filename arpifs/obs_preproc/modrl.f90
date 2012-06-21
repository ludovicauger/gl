      SUBROUTINE MODRL(PREPORT,KRLN,KSQN,PFAC)

!**** *MODRL* - MODIFY REJECTION LIMIT FOR QUALITY CONTROL

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995

!*    PURPOSE
!     -------

!        MODIFY DATUM REJECTION LIMIT FOR QUALITY CONTROL

!*    INTERFACE
!     ---------

!*       CALL MODRL(PREPORT,KRLN,KSQN,PFAC)
!     WHERE PREPORT = THE WHOLE REPORT IN A REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = INDEX OF THE DATUM
!           PFAC    = MODIFICATION FACTOR

!       MODRL IS CALLED FROM

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!*    MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOCH   ,NCMNLV   ,
     &            NRETTBP  ,NRETTOC  ,NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMESQN  ,NCMPPP   ,NCMPRL

      IMPLICIT LOGICAL(L)


      REAL ZFAC(15), PREPORT(KRLN)

#include "fcobs.h"

!*    ------------------------------------------------------------------

!*       1.       INITIALIZE
!                 ----------

!*          1.0   INITIALIZE AND SETUP FACTORS

      PFAC     = 1.0

      ZFAC( 1) = 0.7
      ZFAC( 2) = 0.9
      ZFAC( 3) = 1.0
      ZFAC( 4) = 1.0
      ZFAC( 5) = 1.0
      ZFAC( 6) = 0.6
      ZFAC( 7) = 0.2

      ZFAC( 8) = 1.0
      ZFAC( 9) = 1.0
      ZFAC(10) = 1.0
      ZFAC(11) = 1.0
      ZFAC(12) = 1.0
      ZFAC(13) = 1.0
      ZFAC(14) = 1.0
      ZFAC(15) = 1.0

!*          1.1   AREA AND SUB-TYPE

      ICMOCH = INTREA(PREPORT(NCMOCH))
      IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
      ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)

!*          1.2   PRESSURE AND REFERENCE LEVEL PRESSURE

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))
      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 120
      ENDDO
      CALL ABOR1(' MODRL : SEQUENCE NUMBER NOT FOUND ')
 120  CONTINUE
      ZPRES = PREPORT(IPOS+NCMPPP)
      ZRLPR = PREPORT(IPOS+NCMPRL)

!*          1.3   NUMBER OF DZ LAYERS

      INDZL = MNDZL(ISOBT,IAREA)

!*          1.4   FIND PRESSURE BOUNDS

      DO JL = 1,INDZL
        ZTOPDZ = REAL(MDZLNH(JL,ISOBT,IAREA))
        ZBOTDZ = REAL(MDZLNL(JL,ISOBT,IAREA))
        IF(ZTOPDZ.EQ.ZPRES .AND. ZBOTDZ.EQ.ZRLPR) THEN
          PFAC = ZFAC(JL)
          GOTO 2
        ENDIF
      ENDDO

!*    ------------------------------------------------------------------

!*       2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE MODRL


