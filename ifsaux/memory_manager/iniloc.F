      SUBROUTINE INILOC(KLEN1,KLEN2,KTASKS,KSET)
C
C**** *INILOC* - SUBROUTINE TO INITIALISE MEMORY MANAGER TABLES.
C
C     J. K. GIBSON     E.C.M.W.F.     16/9/81.
C
C           MODIFIED FOR CRAY-XMP     10/6/83     J. K. GIBSON.
C
C           EXTENDED FOR MULTITASKING  9/7/84     D. W. DENT
C
C     PURPOSE.
C     --------
C
C          *INILOC* SETS INITIAL VALUES IN TABLES USED TO DRIVE A SERIES
C     MEMORY MANAGER ROUTINES.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *INILOC(KLEN1,KLEN2,KTASKS)*
C
C               *KLEN1*  - LENGTH OF BLOCK FOR LONG TERM STORAGE.
C               *KLEN2*  - LENGTH OF BLOCKS FOR TEMPORARY STORAGE.
C               *KTASKS* - NUMBER OF TASKS TO BE SUPPORTED.
C               *KSET*   - VALUE TO WHICH MANAGED SPACE SHOULD BE
C                          PRE-SET.
C
C     METHOD.
C     -------
C
C          TABLE VALUES ARE SET TO APPROPRIATE INITIAL VALUES.
C
C     EXTERNALS.
C     ----------
C
C         *LOC*     - REAL FUNCTION TO LOCATE THE ADDRESS OF A VARIABLE.
C         *HPALLOC* - SUBROUTINE TO ALLOCATE MEMORY FROM THE HEAP.
C                     *(ARLIB).*
C
C     SPACE MANAGEMENT
C     ----------------
C
C            KLEN1           KLEN2       KLEN2      KLEN2
C     I--------------------I----------I----------I.........
C            TASK 0          TASK 1      TASK 2     TASK 3
C
C                     N S P A C E
C     I--------------------...........-----------I
C          LONG TERM                   SHORT TERM
C     ^                    ^          ^
C     NBASE                NEXTADL    NEXTADS
C
C     TABLE MANAGEMENT
C     ----------------
C
C     NPTNAML I----------I       NPTNAMS I------I
C     NPTLENL I----------I       NPTLENS I------I
C     NPTLOCL I----------I       NPTLOCS I------I
C     NPTTYPL I----------I
C
C           NMAXTL                 NMAXTS
C     I-------------.....I     I----------........I
C                   ^                     ^
C                   NLENTL                NLENTS
C
C     STATISTICS
C     ----------
C
C     NMXSPL     HIGH WATER MARK FOR NEXTADL
C     NMXSPS     LOW  WATER MARK FOR NEXTADS
C     NMXLNL     HIGH WATER MARK FOR NLENTL
C     NMXLNS     HIGH WATER MARK FOR NLENTS
C     NMNFREE    MINIMUM VALUE OF (NEXTADS-NEXTADL)
C
      IMPLICIT LOGICAL(L)
#include "mmparam.h"
#include "iftabs.h"
C
C     ------------------------------------------------------------------
C
      POINTER (IPTNAML,INAMEL(JPT1MAX)),(IPTNAMS,INAMES(JPT1MAX))
      POINTER (IPTTYPL,ITYPEL(JPT1MAX))
      POINTER (IPTLOCL,ILOCL (JPT1MAX)),(IPTLOCS,ILOCS (JPT1MAX))
      POINTER (IPTLENL,ILENL (JPT1MAX)),(IPTLENS,ILENS (JPT1MAX))
C
      POINTER (IISPACE,IZSPACE(NSPTAB))
C
      DATA IBLANK/8H        /,IDUMMY/8HDUMMY   /
C
C     ------------------------------------------------------------------
C
C*         1.     INITIALISE TABLE 1 (TASK 0).
C                 ---------- ----- -
C
  100 CONTINUE
C
      NSTKLN=10
      LTRSTK=.FALSE.
C
      NDVOUT=6
      IF(KTASKS.GT.JPMTASKS) THEN
         WRITE(NDVOUT,990) JPMTASKS
  990    FORMAT('0*** INILOC ERROR: MEMORY MANAGER CANNOT SUPPORT ',
     +          'MORE THAN ',I4,' TASKS'/)
         CALL ABORT
      ENDIF
      IF(KTASKS.LT.1) KTASKS=1
C
      NLABEL='IFTABS'
C
C*         1.1     TABLE VALUES FOR ALL TASKS EXCEPT TASK 0.
  110 CONTINUE
C
      DO 111 J=2,KTASKS
C
      NMAXTL(J)=JPT3MAX
      NMAXTS(J)=JPT4MAX
      NSPACE(J)=KLEN2
C
  111 CONTINUE
C
C*         1.2     TABLE VALUES FOR TASK 0
C
      NMAXTL(1)=JPT1MAX
      NMAXTS(1)=JPT2MAX
      NSPACE(1)=KLEN1
C
C*         1.3     INITIALISE HASH TABLE.
C
      DO 135 J=1,JPHASH
      NZLOOK(J)=100000001B
135   CONTINUE
C
C
C*         1.4     OTHER VALUES.
C
  140 CONTINUE
      NMMTSKS=KTASKS
      LTRACE=.FALSE.
      LBIGTR=.TRUE.
      LOCINI=.TRUE.
      NTRLIM=100
      NTRNUM=1
      NTRACE=0
C
C     ------------------------------------------------------------------
C
C*         2.     REQUEST HEAP STORAGE.
C                 ------- ---- --------
C
  200 CONTINUE
C
C*         2.1     CALL HEAP ALLOCATION.
  210 CONTINUE
      IHSPACE=KLEN1+(KTASKS-1)*KLEN2
      NSPTAB= NMAXTL(1)*4+NMAXTS(1)*3
     +       +NMAXTL(2)*4*(KTASKS-1)+NMAXTS(2)*3*(KTASKS-1) + 1
      IHPREQ= IHSPACE + NSPTAB
      IABT=1
      IERR=0
      CALL HPALLOC(IBASE,IHPREQ,IERR,IABT)
C
C*     2.2     SET UP TABLE POINTERS.
C
220   CONTINUE
C
C*         INITIALISE TABLE SPACE
C
      IISPACE=IBASE
      IZSPACE(1)='IFTABM'
C
      DO 222 J=2,NSPTAB
      IZSPACE(J)=-1
  222 CONTINUE
C
      IBASE=IBASE+1
C
      DO 225 JT=1,KTASKS
C
      NPTNAML(JT)=IBASE
      IBASE=IBASE+NMAXTL(JT)
      NPTTYPL(JT)=IBASE
      IBASE=IBASE+NMAXTL(JT)
      NPTLENL(JT)=IBASE
      IBASE=IBASE+NMAXTL(JT)
      NPTLOCL(JT)=IBASE
      IBASE=IBASE+NMAXTL(JT)
      NPTNAMS(JT)=IBASE
      IBASE=IBASE+NMAXTS(JT)
      NPTLENS(JT)=IBASE
      IBASE=IBASE+NMAXTS(JT)
      NPTLOCS(JT)=IBASE
      IBASE=IBASE+NMAXTS(JT)
C
  225 CONTINUE
C
C*         2.3     PRE-SET SPACE OBTAINED.
C
  230 CONTINUE
      IISPACE=IBASE
      NPRESET=KSET
C
      DO 232 J=1,IHSPACE
      IZSPACE(J)=KSET
  232 CONTINUE
C
C     ------------------------------------------------------------------
C
C*         3.     INITIALISE TABLES.
C                 ---------- ----- - ---------- ---------
C
C 300 CONTINUE
C
CDIR$ SHORTLOOP
      DO 330 JT=1,KTASKS
C
C*         3.1     TABLE VALUES.
  310 CONTINUE
      IPTNAMS=NPTNAMS(JT)
      IPTLENS=NPTLENS(JT)
      IPTLOCS=NPTLOCS(JT)
      IPTNAML=NPTNAML(JT)
      IPTTYPL=NPTTYPL(JT)
      IPTLENL=NPTLENL(JT)
      IPTLOCL=NPTLOCL(JT)
C
      NBASE(JT)=IBASE
      NEXTADL(JT)=IBASE
      IBASE=IBASE+NSPACE(JT)
      NEXTADS(JT)=IBASE
C
      DO 312 J=1,NMAXTL(JT)
      INAMEL(J)=IBLANK
      ILOCL(J)=0
      ITYPEL(J)=0
      ILENL(J)=0
  312 CONTINUE
C
      DO 314 J=1,NMAXTS(JT)
      INAMES(J)=IBLANK
      ILOCS(J)=0
      ILENS(J)=0
  314 CONTINUE
C
C
C*         3.2     OTHER VALUES.
C
  320 CONTINUE
      NLENTL(JT)=0
      NLENTS(JT)=0
C
      NMXLNL(JT)=0
      NMXLNS(JT)=0
      NMXSPL(JT)=NEXTADL(JT)
      NMXSPS(JT)=NEXTADS(JT)
      NMNFREE(JT)=NSPACE(JT)
C
C
      DO 325 J=1,NSTKLN
      NSTK1(J,JT)=IBLANK
      NSTK2(J,JT)=IBLANK
  325 CONTINUE
C
  330 CONTINUE
C
C     ------------------------------------------------------------------
C
      RETURN
      END
