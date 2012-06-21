      SUBROUTINE MMLIST(KNAME,KLEN,KGRID)
C
C**** *MMLIST* - INTERFACE TRACE ROUTINE.
C
C     J. K. GIBSON     E.C.M.W.F.     16/9/81.
C
C     MODIFIED FOR MULTITASKING
C
C     D. W. DENT       E.C.M.W.F.     10/7/84.
C
C     PURPOSE.
C     --------
C
C          *MMLIST* IS CALLED BY MEMORY MANAGER ROUTINES ON ENTRY WHEN TRACE
C     INFORMATION IS REQUESTED.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *MMLIST(KNAME,KLEN,KGRID)*
C
C               *KNAME*  - NAME PARAMETER PASSED TO MEMORY MANAGER ROUTINE.
C               *KLEN*   - LENGTH OF ARRAY REQUESTED.
C               *KGRID*  - TYPE OR GRID CODE OF ARRAY REQUESTED.
C                         *(KGRID=99* IF TEMPORARY SPACE REQUESTED).
C
C     METHOD.
C     -------
C
C          FIRST, A TRACEBACK IS PRINTED LINKING THE INTERFACE
C     ROUTINE CALLED WITH THE USER ROUTINE FROM WHICH IS WAS CALLED.
C     IF *KNAME* IS NON-BLANK, THEN THERE FOLLOWS A PRINTOUT OF
C     TABLE ENTRIES FOR EITHER LONG TERM STORAGE OR TEMPORARY STORAGE,
C     ACCORDING TO THE VALUE OF *KGRID.*
C
C     EXTERNALS.
C     ----------
C
C          NONE
C
      IMPLICIT LOGICAL(L)
      INTEGER LOC
#include "mmparam.h"
#include "iftabs.h"
      POINTER (IPTNAML,INAMEL(JPT3MAX)),
     I        (IPTTYPL,ITYPEL(JPT3MAX)),
     I        (IPTLENL,ILENL (JPT3MAX)),
     I        (IPTLOCL,ILOCL (JPT3MAX)),
     I        (IPTNAMS,INAMES(JPT4MAX)),
     I        (IPTLENS,ILENS (JPT4MAX)),
     I        (IPTLOCS,ILOCS (JPT4MAX))
      DATA IBLANK/8H        /
C
C     ------------------------------------------------------------------
C
C*         1.     LISTINGS ASSOCIATED WITH LONG TERM STORAGE.
C                 -------- ---------- ---- ---- ---- --------
C
  100 CONTINUE
      NTRNUM=NTRNUM+1
      IF (NTRNUM.GT.NTRLIM) THEN
         CALL OFFTR
         NTRNUM=0
         RETURN
      ENDIF
      IDV=NDVOUT
C
C*         1.1     PRINT TRACEBACK.
  110 CONTINUE
      ITAB=TSKVALUE() + 1
      WRITE(IDV,9910)NSTK1(1,ITAB),ITAB-1,NSTK1(1,ITAB),NSTK2(1,ITAB)
C**   IF (KNAME.EQ.IBLANK) RETURN
C
      IF (KGRID.NE.99) THEN
C
C*         1.2     PRINT LONG TERM STORAGE TABLES
C
  120    CONTINUE
C
         WRITE(IDV,9911)KNAME
         WRITE(IDV,9912)KGRID
C
         DO 150 JT=1,NMMTSKS
C
         IPTNAML=NPTNAML(JT)
         IPTTYPL=NPTTYPL(JT)
         IPTLENL=NPTLENL(JT)
         IPTLOCL=NPTLOCL(JT)
C
         I1=MAX(NLENTL(JT)-NTRACE,1)
         IF (LBIGTR) I1=1
         IF (KLEN.GT.0) WRITE(IDV,9913)KLEN
         WRITE(IDV,9920)  JT-1,
     1        (INAMEL(J),ILENL(J),ILOCL(J),ITYPEL(J),J=I1,NLENTL(JT))
         WRITE(IDV,9921) NEXTADS(JT)-NEXTADL(JT)
C
  150    CONTINUE
C
C
C     ------------------------------------------------------------------
C
C*         2.     LISTINGS ASSOCIATED WITH TEMPORARY SPACE.
C                 -------- ---------- ---- --------- -----
C
  200    CONTINUE
      ELSE
C
C*         2.1     PRINT SHORT TERM STORAGE TABLES
C
  210    CONTINUE
C
CDIR$    SHORTLOOP
         DO 218 JT=1,NMMTSKS
C
         IPTNAMS=NPTNAMS(JT)
         IPTLENS=NPTLENS(JT)
         IPTLOCS=NPTLOCS(JT)
         I1=MAX(NLENTS(JT)-NTRACE,1)
         IF (LBIGTR) I1=1
         WRITE(IDV,9914)KNAME
         IF (KLEN.GT.0) WRITE(IDV,9913)KLEN
         WRITE(IDV,9930)(INAMES(J),ILENS(J),ILOCS(J),J=I1,NLENTS(JT))
         WRITE(IDV,9921) NEXTADS(JT)-NEXTADL(JT)
  218    CONTINUE
C
      ENDIF
C
C     ------------------------------------------------------------------
C
C*         3.     PRINT TASK NUMBER.
C                 ----- ---- -------
C
  300 CONTINUE
      ITASK=TSKVALUE()
      WRITE(IDV,9940)ITASK
C
C     ------------------------------------------------------------------
C
C*         4.     PRINT STATISTICS.
C                 ----- -----------
C
  400 CONTINUE
C
CDIR$ SHORTLOOP
      DO 412 J=1,NMMTSKS
      WRITE(IDV,9950) J-1,NSPACE(J),NEXTADS(J)-NEXTADL(J),NMXLNL(J),
     +                NMXLNS(J),NMXSPL(J)-NBASE(J),
     +                NBASE(J)+NSPACE(J)- NMXSPS(J),NMNFREE(J)
  412 CONTINUE
C
C         HEAP STATISTICS
C
C*         DISABLED
C     CALL HPDUMP(0,'$OUT'L)
C
C     ------------------------------------------------------------------
C
 9910 FORMAT('-INTERFACE TRACE ROUTINE WAS CALLED BY ',A8,' IN TASK ',I4/
     1       ' SUBROUTINE ',A8,' WAS CALLED BY ',A8)
 9911 FORMAT('0CURRENT REQUEST:'/' ARRAY NAME ',A8)
 9912 FORMAT(' ARRAY TYPE ',I8)
 9913 FORMAT(' ARRAY SIZE ',I8)
 9914 FORMAT('0TEMPORARY STORAGE FOR ',A8)
 9920 FORMAT('0TABLE ',I7/
     +       ' NAME       LENGTH  ADDRESS     TYPE'/(1X,A8,3I9))
 9921 FORMAT('0RESIDUAL STORAGE SPACE                   ',I7)
 9930 FORMAT('0  NAME     LENGTH  ADDRESS      '/(1X,A8,2I9))
 9940 FORMAT('-TRACE WAS CALLED FROM TASK NUMBER',I4)
 9950 FORMAT('0TASK              '                           ,I8/
     1       ' TOTAL STORAGE     '                           ,I8/
     1       ' RESIDUAL STORAGE  '                           ,I8/
     1       ' MAXIMUM NUMBER OF TABLE ENTRIES (LONG TERM)  ',I8/
     1       ' MAXIMUM NUMBER OF TABLE ENTRIES (SHORT TERM) ',I8/
     1       ' MAXIMUM SPACE USED (LONG TERM)  '             ,I8/
     1       ' MAXIMUM SPACE USED (SHORT TERM) '             ,I8/
     1       ' MINIMUM FREE SPACE '                          ,I8)
C
C     --------------------------------------------------------------------
C
      RETURN
      END
