      SUBROUTINE MMSWAPN(KLOC1,KLOC2,KTABLE)
C
C**** *MMSWAPN* - MEMORY MANAGER ROUTINE TO SWAP NAMES IN THE NAME TABLE.
C
C     D. W. DENT       E.C.M.W.F.     13/07/84.
C
C
C     PURPOSE.
C     --------
C
C          *MMSWAPN* ALLOWS AN APPLICATION TO DIRECTLY SWAP 2 NAME ENTRIES
C                   IN THE NAME TABLE.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *MMSWAPN(KLOC1,KLOC2,KTABLE)*
C
C               *KLOC1*   - TABLE POSITION FOR FIRST ENTRY.
C               *KLOC2*   - TABLE LOCATION FOR SECOND ENTRY.
C               *KTABLE*  - *OPTIONAL PARAMETER*:
C                           DEFINES WHICH NAME TABLE IS TO BE USED.
C                           IF OMITTED, THE TABLE BELONGING TO THE CURRENTLY
C                           EXECUTING TASK IS CHOSEN.
C
C     METHOD.
C     -------
C
C          THE REQUIRED TABLE IS IDENTIFIED AND THE NAME ENTRIES FOR
C          POSITIONS *KLOC1* AND *KLOC2* ARE SWAPPED.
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
C           *** DISABLE CONNECTION TO TABLE OF RUNNING TASK
C               BECAUSE OF TABLE ENTRY RETURNED BY MMGETL
            ITAB=           1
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
C*         2.     SWAP NAMES IN TABLE
C                 ---- ----- -- -----
C
  200 CONTINUE
C
      ITEMP=INAMEL(KLOC1)
      INAMEL(KLOC1)=INAMEL(KLOC2)
      INAMEL(KLOC2)=ITEMP
C
      RETURN
      END
