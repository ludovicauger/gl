      SUBROUTINE RENAM(KNAME1,KGRID1,KNAME2,KGRID2,KTASK)
C
C**** *RENAM* - MEMORY MANAGER ROUTINE TO RENAME DATA.
C
C     J. K. GIBSON     E.C.M.W.F.     15/09/81.
C
C     MODIFIED FOR CRAY X-MP          06/07/83     J. K. GIBSON.
C
C     MODIFIED FOR MULTITASKING       12/07/84     D. W. DENT.
C
C     PURPOSE.
C     --------
C
C          *RENAM* IS A MEMORY MANAGER ROUTINE USED TO RENAME DATA WHICH IS
C     CURRENTLY KNOWN TO THE MEMORY MANAGER ROUTINES.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *RENAM(KNAME1,KGRID1,KNAME2,KGRID2,KTASK)*
C
C               *KNAME1* - NAME BY WHICH DATA IS CURRENTLY KNOWN.
C               *KGRID1* - GRID CODE CURRENTLY ASSIGNED.
C               *KNAME2* - NAME BY WHICH DATA IS TO BE KNOWN IN FUTURE.
C               *KGRID2* - NEW GRID CODE.
C               *KTASK*  - OPTIONAL PARAMETER:
C                          DEFINES WHICH SET OF TABLES THE ARRAY BELONGS TO.
C                          IF OMITTED, THE TABLES BELONGING TO THE
C                          CURRENTLY EXECUTING TASK ARE ASSUMED.
C
C     METHOD.
C     -------
C
C          TABLES ARE SEARCHED FOR A MATCH FOR *KNAME1.* IF A MATCH IS
C     NOT FOUND THE PROGRAM ABORTS WITH A TRACE MESSAGE. IF A MATCH IS
C     FOUND, THE *GRID* *FORMAT* OF THE MATCHED ENTRY IS COMPARED WITH
C     *KGRID1.* IF THEY AGREE, THE NEW NAME *KNAME2* AND NEW GRID
C     *KGRID2* ARE SUBSTITUTED.
C
C     EXTERNALS.
C     ----------
C
C          *MMERROR* - INTERFACE ERROR REPORTING ROUTINE.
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
C
C*         1.     MATCH ARRAY NAME
C                 ----- ----- ----
C
  100 CONTINUE
C
      IF(NMMTSKS.GT.1) THEN
         IF(NUMARG().EQ.4) THEN
            ISTACK=TSKVALUE()
         ELSE
            ISTACK=KTASK
         ENDIF
      ELSE
         ISTACK=0
      ENDIF
      ITABLE=ISTACK
      ITAB=ITABLE+1
C
      IF(LTRSTK) CALL TRSTAK2(NSTK1(1,ITAB),NSTK2(1,ITAB),NSTKLN)
      IF (LTRACE) CALL MMLIST(KNAME1,0,KGRID1)
C
C*         2.     LOOP OVER ALL MANAGER TABLES
C
  200 CONTINUE
CDIR$ SHORTLOOP
      DO 230 IST=1,NMMTSKS
C
C*         2.1     FIND MATCHING ENTRY AND ALTER IT.
C
C
      IPTNAML=NPTNAML(ITAB)
      IPTTYPL=NPTTYPL(ITAB)
C
  110 CONTINUE
      IND=MATCH2(INAMEL,ITYPEL,NLENTL(ITAB),KNAME1,KGRID1)
      IF (IND.GT.0) THEN
         INAMEL(IND)=KNAME2
         ITYPEL(IND)=KGRID2
         RETURN
      ELSE
C
C*         2.2      NOT YET FOUND.  DECIDE WHICH TABLE TO SEARCH NEXT
C                    --- --- ------  ------ ----- ----- -- ------ ----
C
         IF(IST.EQ.1) THEN
            IF(ISTACK.EQ.0) THEN
              ITABLE=1
                            ELSE
              ITABLE=0
            ENDIF
                      ELSE
            ITABLE=ITABLE+1
            IF(ITABLE.EQ.ISTACK) ITABLE=ITABLE+1
         ENDIF
         ITAB=ITABLE+1
      ENDIF
C
230   CONTINUE
C
C
C     ------------------------------------------------------------------
C
C*         3.     CALL ERROR ROUTINE IF ARRAY NAME NOT MATCHED.
C                 ---- ----- ------- -- ----- ---- --- --------
C
  300    CONTINUE
      CALL MMERROR(KNAME1,0,KGRID1,8)
C
      RETURN
C
C     ------------------------------------------------------------------
C
      END
