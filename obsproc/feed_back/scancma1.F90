SUBROUTINE SCANCMA1(CDRUN   ,&
                    &PGLOCMA ,KGLOCMA ,KGLCMAL,KGLCMAP,KNOCMAM,&
                    &KOCMAREP,POCMAREP,&
                    &KOCMPROR,KOCMREPE,&
                    &PREPORT ,KREPORT ,&
                    &PIGLOCMA,KIGLOCMA,KICMAARL,KIGLCMAP,&
                    &KNOICMAR,KCMRUQNF,KCMRUQNT,&
                    &KCMPROR ,KCMREPE ,KCMREPR                 )

!**** SUBROUTINE SCANCMA1 - PROCESS INPUT CMA DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT BUFR DATA

!**   INTERFACE
!     ---------

!        CALL SCANCMA1(CDRUN   ,
!                      PGLOCMA ,KGLOCMA ,KGLCMAL ,KGLCMAP ,KNOCMAM,
!                      KOCMAREP,POCMAREP,
!                      KOCMPROR,KOCMREPE,
!                      PREPORT ,KREPORT ,
!                      PIGLOCMA,KIGLOCMA,KICMAARL,KIGLCMAP,
!                      KNOICMAR,KCMRUQNF,KCMRUQNT,
!                      KCMPROR ,KCMREPE ,KCMREPR                   )
!     WHERE:
!           CDRUN    = RUN TYPE
!           PGLOCMA  = GLOBAL OLD CMA
!           KGLOCMA  = GLOBAL OLD CMA
!           KOCMAREP = OLD CMA REPORT
!           POCMAREP = OLD CMA REPORT
!           KOCMPROR = 
!           KOCMREPE = 
!           PREPORT  = CMA REPORT
!           KREPORT  = CMA REPORT
!           PIGLOCMA = GLOBAL CMA ARRAY
!           KIGLOCMA = GLOBAL CMA ARRAY
!           KIGLCMAP = GLOBAL CMA ARRAY CURRENT POINTER
!           KNOICMAR = NO. OF CMA REPORTS
!           KCMPROR  =
!           KCMREPE  =
!           KCMREPR  =

!        SCANCMA1 IS CALLED BY CMFDBACK

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, LOOPING OVER INPUT CMA FILES
!     IS STARTED.

!     EXTERNALS
!     ---------

!        OCMSYOUT - PROCESS SYNOP REPORTS
!        OCMAIOUT - PROCESS AIREP REPORTS
!        OCMDROUT - PROCESS DRIBU REPORTS
!        OCMSBOUT - PROCESS SATOB REPORTS
!        OCMTEOUT - PROCESS TEMP REPORTS
!        OCMPIOUT - PROCESS PILOT REPORTS
!        OCMRAOUT - PROCESS HIGH RES. TVOS
!        OCMSTOUT - PROCESS SATEM/TVOS REPORTS
!        OCMPAOUT - PROCESS PAOB REPORTS
!        OCMSCOUT - PROCESS SCAT. REPORTS
!        CMOCTMAP - MAP CMA OBS./CODE TYPES
!        ENDRUN   - ABORT

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,&
            &NMXCRL   ,LICMAMER
USE YOMOCMA  , ONLY : NMXGLOCL ,NMXOCMRL
USE YOMGLP   , ONLY : NOCMA
USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCMLAT   ,NCMLON   ,&
            &NCDTBP   ,NCDTOC
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,&
            &NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,&
            &NRARAD
USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,EPSMAC
USE PARDIA   , ONLY : JPMXSRLL
USE COMDIA   , ONLY : LOPRCMA  ,NSKIPBR
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCMRUQNF
INTEGER_M :: KCMRUQNT
INTEGER_M :: KGLCMAL
INTEGER_M :: KGLCMAP
INTEGER_M :: KICMAARL
INTEGER_M :: KIGLCMAP
INTEGER_M :: KNOCMAM
INTEGER_M :: KNOICMAR

CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL_B ::&
 &PREPORT (NMXCRL  )&

 &,PIGLOCMA(NMXGRCML)&

 &,PGLOCMA (NMXGLOCL)   ,   POCMAREP(NMXOCMRL)

!-----------------------------------------------------------------------

INTEGER_M ::&
 &KREPORT (NMXCRL         )&

 &,KCMPROR (NMXOCT ,NMXOTP ) , KCMREPE (NMXOCT ,NMXOTP )&
 &,KCMREPR (NMXOCT ,NMXOTP )&

 &,KIGLOCMA(NMXGICML       )&

 &,KGLOCMA (NMXGLOCL)   ,   KOCMAREP(NMXOCMRL       )&

 &,KOCMPROR(NMXOCT ,NMXOTP )&
 &,KOCMREPE(NMXOCT ,NMXOTP )

!     LOCAL INTEGER SCALARS
INTEGER_M :: IC, ICCTSQNO, ICCTYP, ICMALEN, ICOTSQNO,&
             &ICOTYP, INEXTCMI, INEXTCML, ISLOT, JSLOT, &
             &KBP, KVAL, KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCMAEND, LLREMOVE, LLTAKEN

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZLAT, ZLON

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"

!*       0.             PRESET
!                       ------


!*          0.0         CMA/OLD CMA MESSAGES TO BE PROCESSED


!*          0.1         CMA/BUFR MESSAGES TO BE PROCESSED

IF(LICMAMER)                     THEN
  WRITE(NOUT,'(''0SUBROUTINE SCANCMA1'')')
  WRITE(NOUT,'('' INPUT CMA REPORTS IN MEMORY'')')
  WRITE(NOUT,'('' LEN. OF CMA ARRAY  :'',I10)') KICMAARL
  WRITE(NOUT,'('' CURRENT CMA POINTER:'',I10)') KIGLCMAP
  WRITE(NOUT,'('' NO. OF CMA REPORTS :'',I10)') KNOICMAR
  WRITE(NOUT,'('' CMA REPORTs NOS. TO PROCESS'',&
   &'' FROM:'',I10,'' TO:'',I10)') KCMRUQNF,KCMRUQNT
ENDIF

!*          0.2         PRESET:
!                       1. INEXTCML = LOCAL NEXT CMA REPORT NO.
!                       2. INEXTCMI = INPUT NEXT CMA REPORT NO.

INEXTCML= 1
INEXTCMI= INEXTCML
IF(LICMAMER)                     THEN
  INEXTCMI= KCMRUQNF
ENDIF

!*          0.3         LOOP OVER TIME SLOTS

DO JSLOT = 1 , NOCMA
  ISLOT    = JSLOT
  LLCMAEND = .FALSE.
!*
!-----------------------------------------------------------------------

!        1.             READ CMA REPORT IN
!                       ------------------

  1 CONTINUE

!*          1.1         LOOP OVER FILES/MEMORY ARRAY


!*          1.2         GET NEXT CMA MESSAGE


!*          1.2.1       CHECK IF PASSED LAST REPORT (ONLY FOR INPUT
!                       CMA/BUFR MEMORY RESIDENT OPTIONS)

  IF(LICMAMER)                     THEN
    IF(INEXTCMI > KCMRUQNT)          THEN
      GO TO 6
    ENDIF
  ENDIF

!*          1.2.2       GET NEXT CMA REPORT

  ICMALEN = NMXCRL
  CALL GETICMAR(ISLOT   ,&
   &PREPORT ,KREPORT ,ICMALEN ,&
   &PIGLOCMA,KIGLOCMA,KIGLCMAP,KICMAARL,&
   &LLCMAEND                            )

!*          1.2.2.1     CHECK IF EOF/END OF ARRAY

  IF(LLCMAEND)                        GO TO 6

!*          1.2.4       CHECK IF CMA REPORT TO BE SKIPPED

  IC = 0
  1241 CONTINUE
  IC = IC + 1
  IF(IC > JPMXSRLL)                           GO TO 130
  IF(NSKIPBR(IC) /= 0)         THEN
    IF(INEXTCMI == NSKIPBR(IC)    )   THEN
      WRITE(NOUT,'(''0SUBROUTINE SCANCMA1'')')
      WRITE(NOUT,'('' CMA REPORT NO. : '',I10,&
       &'' SKIPPED'')')             INEXTCMI
      GO TO 5
    ELSE
      GO TO 1241
    ENDIF
  ENDIF

!*          1.3         PULL RELEVANT PARAMETERS OUT OF CMA REPORT

  130 CONTINUE

!*          1.3.1       OBS./CODE TYPE, LAT/LON

  ICOTYP = KREPORT(NCMOTP)
  ICCTYP = IBITS(KREPORT(NCMOCH),NCDTBP,       NCDTOC )
  CALL CMOCTMAP('CODETOSQ',NOUT,ICOTYP,ICCTYP,ICOTSQNO,ICCTSQNO)
  ZLAT     = PREPORT(NCMLAT)*RDEGREE
  ZLON     = PREPORT(NCMLON)*RDEGREE

!*          1.3.2       UPDATE COUNTER

  KCMPROR (ICCTSQNO,ICOTSQNO) = KCMPROR (ICCTSQNO,ICOTSQNO) + 1

!*          1.5         CHECK IF OBS./CODE/AREA WANTED

  LLREMOVE = .FALSE.
  CALL REPSEL(LLREMOVE,ICOTYP ,ICCTYP ,ZLAT,ZLON)
  IF(LLREMOVE)                                     GO TO 5
!*
!-----------------------------------------------------------------------

!        2.             SAVE
!                       ----

  KOCMPROR(ICCTSQNO,ICOTSQNO) = KOCMPROR(ICCTSQNO,ICOTSQNO) + 1
!*
!-----------------------------------------------------------------------

!        3.             BRANCH OFF ACCORDING TO CMA OBS./CODE TYPE
!                       ------------------------------------------

  LLTAKEN = .FALSE.

!*          3.1         SYNOP

  IF(ICOTYP == NSYNOP)          THEN
    CALL OCMSYOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.2         AIREP

  ELSEIF(ICOTYP == NAIREP)     THEN
    CALL OCMAIOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.3         SATOB

  ELSEIF(ICOTYP == NSATOB)     THEN
    CALL OCMSBOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.4         DRIBU

  ELSEIF(ICOTYP == NDRIBU)     THEN
    CALL OCMDROUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.5         TEMP

  ELSEIF(ICOTYP == NTEMP )     THEN
    CALL OCMTEOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.6         PILOTS

  ELSEIF(ICOTYP == NPILOT)     THEN
    CALL OCMPIOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.7         SATEM(TOVS)

  ELSEIF(ICOTYP == NSATEM)     THEN
    IF(ICCTYP == NGTHR2.OR.ICCTYP == NGTHR1    )      THEN
      CALL OCMRAOUT(LLTAKEN,&
       &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
       &POCMAREP,KOCMAREP                 )
    ELSEIF(ICCTYP == NSTMCD.OR.ICCTYP == NSTOVS    ) THEN
      CALL OCMSTOUT(LLTAKEN,&
       &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
       &POCMAREP,KOCMAREP                 )
    ELSEIF(ICCTYP == NSSMI )          THEN
      CALL OCMSTOUT(LLTAKEN,&
       &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
       &POCMAREP,KOCMAREP                 )
    ELSE
      WRITE(NOUT,'(''0SUBROUTINE SCANCMA1'')')
      WRITE(NOUT,'('' FEEDBACK FOR CODE TYPE:'',I5,&
       &'' NOT PREPARED YET'')') ICCTYP
    ENDIF

!*          3.8         PAOB

  ELSEIF(ICOTYP == NPAOB )     THEN
    CALL OCMPAOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.9         ERS-1

  ELSEIF(ICOTYP == NSCATT)     THEN
    CALL OCMSCOUT(LLTAKEN,&
     &ICOTYP  ,ICCTYP  ,PREPORT,KREPORT,&
     &POCMAREP,KOCMAREP                 )

!*          3.10        RAW RADIANCES

  ELSEIF(ICOTYP == NRARAD)     THEN
  ENDIF
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF OLD CMA FEEDBACK REPORT
!                       ----------------------------------

  IF(.NOT.LLTAKEN)                    GO TO 5

!*          4.2         ADD OR WRITE OUT BUFR FEEDBACK REPORT

  ISLOT = 1
  CALL ADDOCMAR(POCMAREP,KOCMAREP,ISLOT,&
   &PGLOCMA,KGLOCMA,KGLCMAL,KGLCMAP,KNOCMAM)

!*          4.3         STATISTICS


!*          4.3.1       ACCUMULATION ARRAYS AND COUNTERS

  KOCMREPE(ICCTSQNO,ICOTSQNO) = KOCMREPE(ICCTSQNO,ICOTSQNO) + 1
  KCMREPE (ICCTSQNO,ICOTSQNO) = KCMREPE (ICCTSQNO,ICOTSQNO) + 1

!*          4.4         REPORT PRINT OUT


!*          4.4.2       IS THIS CMA REPORT TO BE PRINTED OUT

  IF(LOPRCMA )            THEN
    CALL RETCMA (KREPORT ,PREPORT ,ICMALEN,KCMREPR)
    CALL RETOCMA(KOCMAREP,POCMAREP)
  ENDIF
!*
!-----------------------------------------------------------------------

!        5.             GO FOR NEXT REPORT
!                       ------------------

  5 CONTINUE
  INEXTCML  = INEXTCML + 1
  INEXTCMI  = INEXTCMI + 1
  GO TO 1
!*
!-----------------------------------------------------------------------

!        6.             GO FOR NEXT FILE
!                       ----------------

  6 continue
ENDDO
!*
!-----------------------------------------------------------------------

!        7.             ANYTHING ELSE TO DO
!                       -------------------

!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

RETURN
END SUBROUTINE SCANCMA1
