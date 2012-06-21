      SUBROUTINE SSMIMAS(KSKIP ,KMXLIN,LDLIMA,
     &                   KMXELE,LDELMA,
     &                   KERR                 )

!**** SUBROUTINE SSMIMAS - CREATE THINNING MASK FOR SSM/I

!        L. PHALIPPOU    ECMWF  21/06/96

!     PURPOSE
!     -------

!        THIN SSM/I DATA

!**   INTERFACE
!     ---------
!     INPUT:
!     KSKIP:      NUMBER OF POINTS TO SKIP ALONG/ACROSS SCAN
!     KMXLIN:     MAX NUMBER OF SSM/I LINES IN 1 ORBIT
!     KMXELE:     MAX NUMBER OF ELEMENTS IN 1 SCAN

!     OUTPUT:
!     LDLIMA:     LINE MASK
!     LDELMA:     ELEMENT MASK
!     KERR:       ERROR FLAG (0:OK, -1:FAIL)


!     METHOD
!     ------

!     EXTERNALS
!     ---------

!     HISTORY
!     -------

!....................................................................


      IMPLICIT NONE
      INTEGER KSKIP,KMXLIN,KMXELE
      LOGICAL LDLIMA(KMXLIN),LDELMA(KMXELE)
      INTEGER KERR

!     Local
      INTEGER J

!....................................................................


!*          1. MAKE LINE MASK

      KERR=0
      IF(KSKIP.LT.0) THEN
        KERR=-1
        GO TO 9999
      ENDIF

!     Initialize
      DO J=1,KMXLIN
        LDLIMA(J)=.FALSE.
      ENDDO
!     Mask
      DO J=1,KMXLIN,KSKIP+1
        LDLIMA(J)=.TRUE.
      ENDDO

!*          2. MAKE ELEMENT MASK

!     Initialize
      DO J=1,KMXELE
        LDELMA(J)=.FALSE.
      ENDDO
!     Mask
      DO J=1,KMXELE,KSKIP+1
        LDELMA(J)=.TRUE.
      ENDDO

9999  CONTINUE
      RETURN
      END SUBROUTINE SSMIMAS
      


