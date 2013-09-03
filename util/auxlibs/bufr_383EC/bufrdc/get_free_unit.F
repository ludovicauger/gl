C Copyright 1981-2007 ECMWF
C
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      SUBROUTINE GET_FREE_UNIT(KUNIT)
C
C**** *CTABLE*
C
C
C     PURPOSE.
C     --------
C        Get free unit number  
C         
C
C**   INTERFACE.
C     ----------
C          NONE.
C
C
C
C
C     *METHOD.
C      -------
C          NONE.
C
C
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C
C
C
C     REFERENCE.
C     ----------
C
C
C     AUTHOR.

C          M. DRAGOSAVAC       *ECMWF*       JANUARY 2008.
C
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
C
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)

C
      DO I=10,300
         INQUIRE(UNIT=i,IOSTAT=IOS,OPENED=OPENED)
         IF(.NOT.OPENED) THEN
            KUNIT=I
            GO TO 100
         END IF
      END DO
100   CONTINUE
      END 
