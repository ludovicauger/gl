      SUBROUTINE MMPUTN(KNAME,KLOC,KTABLE)
C
C**** *MMPUTN* - MEMORY MANAGER ROUTINE TO ENTER INTO THE NAME TABLE.
C
C     D. W. DENT       E.C.M.W.F.     13/07/84.
C
C
C     PURPOSE.
C     --------
C
C          *MMPUTN* ALLOWS AN APPLICATION TO DIRECTLY OVERWRITE AN ENTRY
C                   IN THE NAME TABLE.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *MMPUTN(KNAME,KLOC,KTABLE)*
C
C               *KNAME*   - NAME TO BE INSERTED INTO THE NAME TABLE.
C               *KLOC*    - TABLE LOCATION WHERE *KNAME* IS TO BE INSERTED.
C               *KTABLE*  - *OPTIONAL PARAMETER*:
C                           DEFINES WHICH NAME TABLE IS TO BE USED.
C                           IF OMITTED, THE TABLE BELONGING TO THE CURRENTLY
C                           EXECUTING TASK IS CHOSEN.
C
C     METHOD.
C     -------
C
C          THE REQUIRED TABLE IS IDENTIFIED AND *KNAME* IS STORED
C          INTO POSITION *KLOC*.
C
C     EXTERNALS.
C     ----------
C
C           *TSKVALUE*     - TO RETRIEVE THE NUMBER OF THE CURRENT TASK.
C
      IMPLICIT LOGICAL(L)
#include "mmparam.h"
#include "iftabs.h"
      POINTER (IPTNAML,INAMEL(JPT3MAX)),
     I        (IPTTYPL,ITYPEL(JPT3MAX)),
     I        (IPTLENL,ILENL (JPT3MAX)),
     I        (IPTLOCL,ILOCL (JPT3MAX)),
     I        (IPTNAMS,INAMES(JPT4MAX)),
     I        (IPTLENS,ILENS (JPT4MAX)),
     I        (IPTLOCS,ILOCS (JPT4MAX))
C
C     ------------------------------------------------------------------
C
C*         1.     FIND WHICH TABLE IS REQUIRED
C                 ---- ----- ----- -- --------
C
  100 CONTINUE
C
      IF(NMMTSKS.GT.1) THEN
         IF(NUMARG().EQ.2) THEN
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
      IPTNAML=NPTNAML(ITAB)
C
C*         2.     INSERT NAME INTO TABLE
C                 ------ ---- ---- -----
C
  200 CONTINUE
C
      INAMEL(KLOC)=KNAME
C
      RETURN
      END
