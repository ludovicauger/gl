C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C


      SUBROUTINE REMSP (STRING)
C
C---->
C**** REMSP - Remove leading spaces from character string.
C     NAME       : REMSP
C
C     FUNCTION   : LEFT JUSTIFY CHARACTER STRING BY REMOVING
C                  ANY LEADING SPACES.
C
C     INPUT      : STRING = CHARACTER STRING, WITH OR WITHOUT
C                           LEADING SPACES.
C
C     OUTPUT     : STRING = CHARACTER STRING LEFT JUSTIFIED.
C
C         JOHN HENNESSY, ECMWF, 16TH APRIL 1985
C
C     ---------------------------------------------------------------
C----<
C
      CHARACTER*(*) STRING
C
      DO 100 I=1,LEN(STRING)
         IF (STRING(I:I).NE.' ') GO TO 200
  100 CONTINUE
C
C     Blank line.
C
      RETURN
C
C     Left justify string.
C
  200 STRING(1:) = STRING(I:)
C
      RETURN
      END
