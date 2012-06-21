      SUBROUTINE LOCATE(KPT,CDNAME,KGRID,KSTACK)
C
C**** *LOCATE* - MEMORY MANAGER ROUTINE TO REQUEST DATA.
C
C     J. K. GIBSON     E.C.M.W.F.     15/9/81.
C
C     MODIFIED FOR CRAY X-MP          06/07/83     J. K. GIBSON.
C
C     MODIFIED FOR MULTITASKING        9/07/84     D. W. DENT.
C
C     PURPOSE.
C     --------
C
C          *LOCATE* IS A MEMORY MANAGER ROUTINE USED TO REQUEST DATA WHICH
C     IS EXPECTED TO BE AVAILABLE IN AN ARRAY AT SOME UNKNOWN LOCATION,
C     OR WHICH CAN BE INTERPOLATED FROM AN ARRAY CONTAINING SUITABLE
C     VALUES. THE REQUESTED DATA MUST PREVIOUSLY HAVE BEEN REPORTED TO
C     THE SYSTEM OF MEMORY MANAGER ROUTINES EITHER THROUGH A CALL TO *ALLOC*
C     OR THROUGH THE INPUT/OUTPUT INTERFACE.
C
C     INTERFACE.
C     ----------
C
C          *CALL* *LOCATE(KPT,CDNAME,KGRID,KGRID)*
C
C               *KPT*   - *POINTER* VARIABLE FOR REQUESTED ARRAY.
C               *CDNAME* - NAME OF REQUESTED ARRAY (8 CHARACTERS).
C               *KGRID* - GRID CODE FOR *GRID* *FORMAT* OF ARRAY.
C                        *NB* IF GRID CODES OF REQUIRED AND AVAILABLE
C                         DATA DO NOT MATCH, IT WILL BE ASSUMED THAT A
C                         SIMPLE CALL TO AN INTERPOLATION ROUTINE WILL
C                         MAP THE AVAILABLE DATA TO THE FORMAT REQUIRED.
C               *KSTACK*- *OPTIONAL PARAMETER*
C                         *INTEGER* DEFINING WHICH TABLE TO SEARCH FIRST
C                         FOR THE REQUESTED ARRAY.
C                         IF THIS PARAMETER IS OMITTED, *LOCATE* WILL
C                         CHOOSE THE TABLE BELONGING TO THE CURRENT TASK.
C
C     METHOD.
C     -------
C
C          TABLES ARE SEARCHED FOR A MATCH FOR *CDNAME.* IF A MATCH IS
C     NOT FOUND THE PROGRAMME ABORTS WITH A TRACE MESSAGE. IF A MATCH IS
C     FOUND, THE *GRID* *FORMAT* OF THE MATCHED ENTRY IS COMPARED WITH
C     *KGRID.* IF THEY AGREE, THE POINTER VARIABLE *KPT* IS SET TO BASE
C     THE DATA ARRAY LOCATED.
C
C     EXTERNALS.
C     ----------
C
C          *INTFLD* - ROUTINE TO INTERPOLATE BETWEEN GRID FORMATS.
C          *MMERROR* - INTERFACE ERROR REPORTING ROUTINE.
C           *TSKVALUE*     - TO RETRIEVE THE NUMBER OF THE CURRENT TASK.
C
      IMPLICIT LOGICAL(L)
#include "mmparam.h"
#include "iftabs.h"
      CHARACTER CDNAME*(*)
      CHARACTER CLNAME*8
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
#include "comhash.h"
C
C     ------------------------------------------------------------------
C
C*         1.     IDENTIFY WHICH TABLE TO SEARCH FIRST.
C                 -------- ----- ----- -- ------ ------
C
  100 CONTINUE
      CLNAME='        '
      ILENNM=LEN(CDNAME)
      IF(ILENNM.GT.8) THEN
         WRITE(NDVOUT,'(2A)') '0LOCATE : NAME > 8 CHAR',CDNAME
         ILENNM=8
      ENDIF   
      CLNAME=CDNAME(1:ILENNM)
      READ(CLNAME,'(A8)') INAME
      IF(.NOT.LOCINI) THEN
         WRITE(NDVOUT,'(A)') '0MEMORY MANAGER NOT INITIALISED'
         CALL ABORT
      ENDIF
C
      IF(NMMTSKS.GT.1) THEN
         IF(NUMARG().EQ.3) THEN
            ISTACK=TSKVALUE()
         ELSE
            ISTACK=KSTACK
         ENDIF
      ELSE
         ISTACK=0
      ENDIF
      ITABLE=ISTACK
      ITAB=ITABLE+1
C
      IF(LTRSTK) CALL TRSTAK2(NSTK1(1,ITAB),NSTK2(1,ITAB),NSTKLN)
      ILEN=0
      IF (LTRACE) CALL MMLIST(INAME,ILEN,KGRID)
C
C*         2.     MATCH ARRAY NAME AND RETURN POINTER IN KPT.
C                 ----- ----- ---- --- ------ ------- -- ----
C
  200 CONTINUE
C
C
C         2.0     TRY HASH TABLE ENTRY FIRST
C
      IPT=IHASH(INAME,KGRID)
      ITABH=SHIFTR(NZLOOK(IPT),24)
      IPTNAML=NPTNAML(ITABH)
      IPTTYPL=NPTTYPL(ITABH)
      IPTLOCL=NPTLOCL(ITABH)
      IENTRY=AND(NZLOOK(IPT),77777777B)
C
      IF(INAMEL(IENTRY).EQ.INAME.AND.ITYPEL(IENTRY).EQ.KGRID) THEN
         KPT=ILOCL(IENTRY)
         RETURN
      ENDIF
C
C         HASH TABLE ENTRY FAILED...SEARCH TABLES FOR ENTRY
C
C
C*         2.1    LOOP OVER ALL TABLES
C                 ---- ---- --- ------
C
CDIR$ SHORTLOOP
      DO 230 IST=1,NMMTSKS
C
         IPTNAML=NPTNAML(ITAB)
         IPTTYPL=NPTTYPL(ITAB)
         IPTLOCL=NPTLOCL(ITAB)
C
C*         2.2     FIND MATCHING ENTRY AND RETURN DETAILS.
C                  ---- -------- ----- --- ------ -------
C
  220 CONTINUE
      IENTRY=MATCH2(INAMEL,ITYPEL,NLENTL(ITAB),INAME,KGRID)
      IF (IENTRY.GT.0) THEN
         KPT=ILOCL(IENTRY)
         RETURN
      ELSE
C
C*         2.3      NOT YET FOUND.  DECIDE WHICH TABLE TO SEARCH NEXT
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
         CALL MMERROR(INAME,ILEN,KGRID,2)
C
C     ------------------------------------------------------------------
C
      RETURN
      END
