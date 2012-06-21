      SUBROUTINE MMGETL(KLEN,KTABLE)
C
C**** *MMGETL* - MEMORY MANAGER ROUTINE TO RETRIEVE THE TABLE LENGTH.
C
C     D. W. DENT       E.C.M.W.F.     13/07/84.
C
C
C     PURPOSE.
C     --------
C
C          *MMGETL* ALLOWS AN APPLICATION TO FIND THE LENGTH OF THE
C                   LONG TERM STORAGE TABLES.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *MMGETL(KLEN,KTABLE)*
C
C               *KLEN*    - CURRENT TABLE LENGTH.
C                           DISPLACED FROM THE BEGINNING OF TABLE 0.
C               *KTABLE*  - *OPTIONAL PARAMETER*:
C                           DEFINES WHICH NAME TABLE IS TO BE USED.
C                           IF OMITTED, THE TABLE BELONGING TO THE CURRENTLY
C                           EXECUTING TASK IS CHOSEN.
C
C     METHOD.
C     -------
C
C          THE REQUIRED TABLE IS IDENTIFIED AND *KLEN* IS RETRIEVED.
C
C     EXTERNALS.
C     ----------
C
C           *TSKVALUE*     - TO RETRIEVE THE NUMBER OF THE CURRENT TASK.
C
      IMPLICIT LOGICAL(L)
#include "mmparam.h"
#include "iftabs.h"
C
C     ------------------------------------------------------------------
C
C*         1.     FIND WHICH TABLE IS REQUIRED
C                 ---- ----- ----- -- --------
C
  100 CONTINUE
C
      IF(NMMTSKS.GT.1) THEN
         IF(NUMARG().EQ.1) THEN
            ITAB=TSKVALUE() + 1
         ELSE
            ITAB=KTABLE     + 1
         ENDIF
      ELSE
         ITAB=1
      ENDIF
C
      IF(LTRSTK) CALL TRSTAK2(NSTK1(1,ITAB),NSTK2(1,ITAB),NSTKLN)
C
C*         2.     RETRIEVE TABLE LENGTH.
C                 -------- ----- -------
C
  200 CONTINUE
C
      IF(ITAB.EQ.1) THEN
         KLEN=NLENTL(ITAB)
      ELSE
C             ADD DISPLACEMENT FROM BEGINNING OF TABLE 0.
         KLEN=NLENTL(ITAB)+NPTNAML(ITAB)-NPTNAML(1)
      ENDIF
C
      RETURN
      END
