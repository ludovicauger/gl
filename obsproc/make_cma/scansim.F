      SUBROUTINE SCANSIM (CDRUN   ,
     &                    KSIMREP ,PSIMREP ,
     &                    PIGLOSIM,KIGLOSIM,KISIMARL,KIGLSIMP,
     &                    KNOISIMM,KSIMUQNF,KSIMUQNT,
     &                    KSIPROR ,KSIREPE ,
     &                    KREPSQN ,
     &                    PREPORT ,PHEADER ,PBODYE  ,
     &                    KREPORT ,KHEADER ,KBODYE  ,
     &                    POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
     &                    KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &                    KSATIDS ,KNOSATOB                            )

!**** SUBROUTINE SCANSIM  - PROCESS INPUT SIMULATED DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT SIMULATED DATA

!**   INTERFACE
!     ---------

!        CALL SCANSIM (CDRUN   ,
!                      KSIMREP ,PSIMREP ,
!                      PIGLOSIM,KIGLOSIM,KISIMARL,KIGLSIMP,
!                      KNOISIMM,KSIMUQNF,KSIMUQNT,
!                      KCMPROR ,KCMREPE ,
!                      KCMPROR ,KCMREPE ,
!                      PREPORT ,PHEADER ,PBODYE  ,
!                      KREPORT ,KHEADER ,KBODYE  ,
!                      POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
!                      KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
!                      KSATIDS ,KNOSATOB                            )
!     WHERE:
!           CDRUN    = RUN TYPE
!           KSIMREP  = INPUT SIM. OBS. MESSAGE
!           PSIMREP  = INPUT SIM. OBS. MESSAGE
!           PIGLOSIM = INPUT GLOBAL SIM. OBS. ARRAY
!           KIGLOSIM = INPUT GLOBAL SIM. OBS. ARRAY
!           KIGLSIMP = CURRENT POINTER OF INPUT SIM. OBS. GLOBAL ARRAY
!           KNOISIMM = INPUT NO. OF INPUT SIM. OBS. MESSAGES
!           KSIMUQNF = STARTING NO. OF SIM. OBS. MESSEGE TO PROCESS
!           KSIMUQNT = ENDING NO. OF SIM. OBS. MESSEGE TO PROCESS
!           PREPORT  = CMA REPORT
!           PHEADER  = CMA HEADER
!           PBODYE   = CMA BODY ENTRY
!           KREPORT  = CMA REPORT
!           KHEADER  = CMA HEADER
!           KBODYE   = CMA BODY ENTRY
!           POGLOCMA = OUTPUT GLOBAL CMA ARRAY
!           KOGLOCMA = OUTPUT GLOBAL CMA ARRAY
!           KOGLCMAP = CURRENT POINTER OF OUTPUT GLOBAL CMA ARRAY
!           KNOOCMAM = NO. OF OUTPUT CMA REPORTS
!           KMXCMARL = MAX. LEN. OF A CMA REOPORT
!           KCMPROR  = ACCUMULATION ARRAY FOR PROCESSED CMA REPORTS
!           KCMREPE  = ACCUMULATION ARRAY FOR EXTRACTED CMA REPORTS
!           KCMREPR  = ACCUMULATION ARRAY FOR RETREIVED CMA REPORTS
!           KCMREPL  = ACCUMULATION ARRAY FOR CMA REPORTS LENGTHS
!           KSATIDS  =
!           KNOSATOB =

!        SCANSIM  IS CALLED BY MAKECMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, LOOPING OVER INPUT SIM. OBS. FILES
!     IS STARTED AND AN APPROPIRIATE ACTION TAKEN.

!     EXTERNALS
!     ---------

!        GETISIMR- GET INPIT SIM. OBS.
!        CMOCTMAP- MAP OBS./CODE TYPES
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMSIM   , ONLY : LISIMMER ,NMXGISML ,NMXGRSML ,NMXSRL
      USE YOMSIMF  , ONLY : NSIOTP   ,NSICTP   ,NSILAT   ,NSILON
      USE YOMGLP   , ONLY : NO6HTSL  ,NOSFPTS
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NGTHR1   ,NGTHR2   ,NPAOB    ,NSCATT   ,NRARAD
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE COMDIA   , ONLY : LOPRCMA
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & PSIMREP (NMXSRL  )

     & ,PREPORT (NMXCRL  )  ,  PHEADER (NMXHEL   )  ,  PBODYE (NMXBEL)

     & ,POGLOCMA(NMXGRCML)

     & ,PIGLOSIM(NMXGRSML)


!-----------------------------------------------------------------------

      INTEGER
     & KSIMREP (NMXSRL         )

     & ,KREPORT (NMXCRL         ) , KHEADER(NMXHEL) , KBODYE(NMXBEL)

     & ,KSIPROR (NMXOCT ,NMXOTP ) , KSIREPE (NMXOCT ,NMXOTP )

     & ,KCMPROR (NMXOCT ,NMXOTP ) , KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP ) , KCMREPL (NMXOCT ,NMXOTP )

     & ,KOGLOCMA(NMXGICML       )

     & ,KIGLOSIM(NMXGISML       )

     & ,KSATIDS (NMXSATS        ) , KNOSATOB(NMXSATS        )

!-----------------------------------------------------------------------

#include "stmfun.h"

!*       1.             PRESET
!                       ------


!*          1.0         OUTPUT TIME SLOT

      ISLOT = 1

!*          1.1         SIMULATED OBS. MESSAGES TO BE PROCESSED

      IF(LISIMMER)                     THEN
        WRITE(NOUT,'(''0SUBROUTINE SCANSIM'')')
        WRITE(NOUT,'('' INPUT SIM. OBS. IN MEMORRY'')')
        WRITE(NOUT,'('' LEN. OF SIM. OBS. ARRAY  :'',I10)') KISIMARL
        WRITE(NOUT,'('' CURRENT SIM. OBS. POINTER:'',I10)') KIGLSIMP
        WRITE(NOUT,'('' NO. OF SIM. OBS.         :'',I10)') KNOISIMM
        WRITE(NOUT,'('' SIM. OBS. NOS. TO PROCESS'',
     &   '' FROM:'',I10,'' TO:'',I10)') KSIMUQNF,KSIMUQNT
      ENDIF

!*          1.3         PRESET:
!                       1. INEXTSML= LOCAL NEXT SIMULATED OBS. MES. NO.
!                       2. INEXTSMI= INPUT NEXT SIMULATED OBS. MES. NO.

      INEXTSML= 1
      INEXTSMI= INEXTSML
      IF(LISIMMER)                     THEN
        INEXTSMI= KSIMUQNF
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             READ SIMULATED OBS. REPORT IN
!                       -----------------------------


!*          2.0         PRESET TIME SLOT/SIMULATED OBS. FILE PASS

      IPASSSL = 0

!*          2.1         LOOP OVER 6HR TIME SLOTS

 210  CONTINUE
      IF(.NOT.LISIMMER)                     THEN
        IPASSSL = IPASSSL + 1
        IF(IPASSSL.GT.NO6HTSL )               GO TO 7
      ENDIF  
      IPASSFL = 0

!*          2.2         LOOP OVER SIM. OBS. FILES/MEMORY ARRAY

 220  CONTINUE
      LLEND    = .FALSE.

!*          2.2.1       IF FILE RESIDENT SIM. OBS.

      IF(.NOT.LISIMMER)                     THEN
        IPASSFL  = IPASSFL + 1
        IF(IPASSFL.GT.NOSFPTS)               GO TO 210
        LLFILE   = .TRUE.
      ENDIF

!*          2.3         GET NEXT SIM. OBS.

 230  CONTINUE

!*          2.3.1       CHECK IF PASSED LAST MESSAGE (ONLY FOR INPUT
!                       SIM. OBS. MESSAGES MEMORY RESIDENT OPTION)

      IF(LISIMMER)                     THEN
        IF(INEXTSMI.GT.KSIMUQNT)         THEN
          GO TO 7
        ENDIF
      ENDIF

!*          2.3.2       GET IT

      ILEN     = 0
      CALL GETISIMR(PSIMREP ,KSIMREP ,ILEN    ,
     &              PIGLOSIM,KIGLOSIM,KISIMARL,KIGLSIMP,
     &              KNOISIMM,INEXTSML,
     &              IPASSSL ,IPASSFL ,LLFILE  ,LLEND    )  

!*          2.3.3       CHECKS IF FILE RESIDENT

      IF(.NOT.LISIMMER)                     THEN
        IF(.NOT.LLFILE)                 GO TO 7
        IF(LLEND)                       GO TO 7

!*          2.3.4       CHECKS IF MEMORY RESIDENT

      ELSE
        IF(LLEND)                       GO TO 7
      ENDIF

!*          2.4         OBS./CODE TYPE AND THEIR MAPPING

      ISOBTYP = NINT(PSIMREP(NSIOTP))
      ISCDTYP = NINT(PSIMREP(NSICTP))
      CALL CMOCTMAP('CODETOSQ',NOUT,ISOBTYP,ISCDTYP,ISOTSQN,ISCDSQN)

!*          2.5         UPDATE SIM. OBS. PROCESSED COUNTER

      KSIPROR(ISCDSQN ,ISOTSQN ) = KSIPROR(ISCDSQN ,ISOTSQN ) + 1

!*          2.6         CHECK IF OBS. WANTED

      ZLAT     = PSIMREP(NSILAT)
      ZLON     = PSIMREP(NSILON)
      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,ISOBTYP,ISCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 6
!*
!-----------------------------------------------------------------------

!        3.             PROCESS INPUT SIM. OBS. REPORTS
!                       -------------------------------


!*          3.0         PRESET

      LLMESAGE = .FALSE.
      LLTAKEN  = .FALSE.
      IREPLEN  = 0

!*          3.0.1       GET CMA HEADER LENGTH

      IHEADFL  = 0
      IHEADOL  = 0
      IHEADERL = IHEADFL + IHEADOL
      CALL GETHEADL(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &              IHEADFL,IHEADOL,IHEADERL          )

!*          3.0.2       GET CMA BODY ENTRY LENGTH

      IBODYEFL = 0
      IBODYERL = 0
      IBODYETL = 0
      IBODYEL  = IBODYEFL + IBODYERL + IBODYERL
      CALL GETBODYL(ISOBTYP ,ISCDTYP ,ISOTSQN ,ISCDSQN ,
     &              IBODYEFL,IBODYERL,IBODYETL,IBODYEL  )

!*          3.0.3       UPDATE PROCESSED CMA's COUNTER

      KCMPROR(ISCDSQN ,ISOTSQN ) = KCMPROR(ISCDSQN ,ISOTSQN ) + 1

!*          3.1         SYNOP

      IF(ISOBTYP.EQ.NSYNOP)          THEN
        CALL SIMSYIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.2         AIREP

      ELSEIF(ISOBTYP.EQ.NAIREP)     THEN
        CALL SIMAIIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.3         SATOB

      ELSEIF(ISOBTYP.EQ.NSATOB)     THEN
        CALL SIMSBIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.4         DRIBU

      ELSEIF(ISOBTYP.EQ.NDRIBU)     THEN
        CALL SIMDRIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.5         TEMP

      ELSEIF(ISOBTYP.EQ.NTEMP )     THEN
        CALL SIMTEIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.6         PILOTS

      ELSEIF(ISOBTYP.EQ.NPILOT)     THEN
        CALL SIMPIIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.7         SATEM(TOVS)

      ELSEIF(ISOBTYP.EQ.NSATEM)     THEN
        IF(ISCDTYP.EQ.NSTMCD.OR.
     &   ISCDTYP.EQ.NSTOVS    )      THEN
          CALL SIMSTIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &     PSIMREP,KSIMREP,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,KREPSQN,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )
        ELSEIF(ISCDTYP.EQ.NGTHR2.OR.
     &   ISCDTYP.EQ.NGTHR1    ) THEN
          CALL SIMRAIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &     PSIMREP,KSIMREP,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT,KREPORT,IREPLEN,KREPSQN,
     &     PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )
        ENDIF

!*          3.8         PAOB

      ELSEIF(ISOBTYP.EQ.NPAOB )     THEN
        CALL SIMPAIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
     &   PSIMREP,KSIMREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.9         SCAT

      ELSEIF(ISOBTYP.EQ.NSCATT)     THEN
!        CALL SIMSCIN(ISOBTYP,ISCDTYP,ISOTSQN ,ISCDSQN ,
!    1                PSIMREP,KSIMREP,
!    2                LLMESAGE,LLTAKEN,
!    3                PREPORT,KREPORT,IREPLEN,KREPSQN,
!    4                PHEADER,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
!    5                PBODYE ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
!    6                                                  IBODYETL )

!*          3.10        RAW RADIANCES

      ELSEIF(ISOBTYP.EQ.NRARAD)     THEN

!*          3.11        UNKNOWN SIM. OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCANSIM '')')
        WRITE(NOUT,'('' UNKNOWN SIM. OBS. TYPE'')')
        WRITE(NOUT,'('' SIM. OBS. TYPE: '',I10)') ISOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             ADD REPORT ONTO A FILE OR A COLLECTION ARRAY
!                       --------------------------------------------

      IF(.NOT.LLTAKEN)                               GO TO 5

!*          4.0         FIND OUT/CHECK SLOT NO.


!*          4.0.1       SLOT NO.


!*          4.1         STATISTICS ON EXTRACTED REPORTS


!*          4.1.1       ACCUMULATION ARRAYS AND COUNTERS

      KSIREPE(ISCDSQN ,ISOTSQN ) = KSIREPE(ISCDSQN ,ISOTSQN ) + 1
      KCMREPE(ISCDSQN ,ISOTSQN ) = KCMREPE(ISCDSQN ,ISOTSQN ) + 1
      IF(IREPLEN.GT.KMXCMARL)      THEN
        KMXCMARL = IREPLEN
      ENDIF

!*          4.1.2       TOTAL LENGTH OF CMA REPORTS

      KCMREPL(ISCDSQN ,ISOTSQN ) = KCMREPL(ISCDSQN ,ISOTSQN ) +
     &                             IREPLEN

!*          4.1.3       IS THIS CMA REPORT TO BE PRINTED OUT

      IF(LOPRCMA )            THEN
        CALL RETCMA(KREPORT,PREPORT,IREPLEN,KCMREPR)
      ENDIF

!*          4.2         ADD A CMA REPORT

      CALL ADDCMAR (PREPORT ,KREPORT ,IREPLEN,
     &              ISLOT   ,
     &              POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM)
!*
!-----------------------------------------------------------------------

!        5.             GO FOR NEXT MESSAGE
!                       -------------------

 5    CONTINUE
      INEXTSML  = INEXTSML + 1
      INEXTSMI  = INEXTSMI + 1
      GO TO 230 
!*
!-----------------------------------------------------------------------

!        6.             GO FOR NEXT FILE
!                       ----------------

 6    CONTINUE
      GO TO 220
!*
!-----------------------------------------------------------------------

!        7.             ANYTHING ELSE TO DO
!                       -------------------

 7    CONTINUE
!*
!-----------------------------------------------------------------------

!        8.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SCANSIM
