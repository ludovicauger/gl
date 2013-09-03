C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      SUBROUTINE BUSTOP(KSTOP)
C
C**** *BUSTOP*
C
C
C     PURPOSE.
C     --------
C            SETS VARIABLE KPMISS,KPRUS,KOKEY,KOFL INTO COMMON BLOCK.
C
C**   INTERFACE.
C     ----------
C
C          *CALL* *BUSTOP(KSTOP)*
C
C        INPUT :
C               *KSTOP*   -  INTEGER CONSTANT
C
C
C     METHOD.
C     -------
C
C
C     EXTERNALS.
C     ----------
C
C          NONE
C
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       15/09/2007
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
#     include "parameter.F"
#     include "bcomwt.F"
#     include "bcomdefc.F"
C
      CHARACTER*4 CECMWF      
C
C     ------------------------------------------------------------------
C
C*          1.   SET CONSTANTS.
C                --------------
 100  CONTINUE
C
      IF(CECMWF.NE.'ECMF') THEN
         IERR=0
         CALL BUEVAR(IERR)
         CECMWF='ECMF'
      END IF
C
      NSTOP=KSTOP
C
      RETURN
      END
