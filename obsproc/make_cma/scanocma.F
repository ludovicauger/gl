      SUBROUTINE SCANOCMA(CDRUN   ,
     &                    KOCMAREP,POCMAREP,
     &                    PIRWOCMA,KIRWOCMA,KTABLE  ,
     &                    KOCMPROR,KOCMREPE,
     &                    KREPSQN ,
     &                    PREPORT ,PHEADER ,PBODYE  ,
     &                    KREPORT ,KHEADER ,KBODYE  ,
     &                    POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
     &                    KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &                    KSATIDS ,KNOSATOB                            )

!**** SUBROUTINE SCANOCMA - PROCESS INPUT OLD CMA DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT OLD CMA  DATA

!**   INTERFACE
!     ---------

!        CALL SCANOCMA(CDRUN   ,
!                      KOCMAREP,POCMAREP,
!                      PIRWOCMA,KIRWOCMA,KTABLE  ,
!                      KOCMPROR,KOCMREPE,
!                      KREPSQN ,
!                      PREPORT ,PHEADER ,PBODYE  ,
!                      KREPORT ,KHEADER ,KBODYE  ,
!                      POGLOCMA,KOGLOCMA,KOCMAARL,KOGLCMAP,KNOOCMAM,
!                      KMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
!                      KSATIDS ,KNOSATOB                            )
!     WHERE:
!           CDRUN    = RUN TYPE
!           KOCMAREP = INPUT OLD CMA OBS. MESSAGE
!           POCMAREP = INPUT OLD CMA OBS. MESSAGE
!           PIRWOCMA = INPUT GLOBAL OLD CMA OBS. ROW ARRAY
!           KIRWOCMA = INPUT GLOBAL OLD CMA OBS. ROW ARRAY
!           KTABLE   = TBALE
!           KOCMPROR =
!           KOCMREPE =
!           KREPSQN  =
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
!           KNSAT3OB =

!        SCANOCMA IS CALLED BY MAKECMA

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, LOOPING OVER INPUT OLD CMA OBS.
!     IS STARTED AND AN APPROPIRIATE ACTION TAKEN.

!     EXTERNALS
!     ---------

!        GETIOCMR- GET INPUT OLD CMA REPORT
!        ENDRUN  - ABORT
!        CMOCTMAP- MAP CMA OBS./CODE TYPES

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXBEL   ,NMXHEL   ,NMXCRL
      USE YOMCMHDR , ONLY : NCMSID
      USE YOMOCMA  , ONLY : NLATM    ,NMXROCML ,NMXOCMRL ,NMXROWS  ,
     &            NINLEN
      USE YOMOCMAF , ONLY : NOCMRLN  ,NOCMOTP  ,NOCMITY  ,NOCMLAT  ,
     &            NOCMLON
      USE YOMGLP   , ONLY : NO6HTSL  ,NOCFPTS
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE COMDIA   , ONLY : LOPRCMA
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & POCMAREP(NMXOCMRL)

     & ,PREPORT (NMXCRL  )  ,  PHEADER (NMXHEL   )  ,  PBODYE (NMXBEL)

     & ,POGLOCMA(NMXGRCML)

     & ,PIRWOCMA(NMXROCML)


!-----------------------------------------------------------------------

      INTEGER
     & KOCMAREP(NMXOCMRL       )

     & ,KREPORT (NMXCRL         ) , KHEADER(NMXHEL) , KBODYE(NMXBEL)

     & ,KOCMPROR(NMXOCT ,NMXOTP ) , KOCMREPE(NMXOCT ,NMXOTP )

     & ,KCMPROR (NMXOCT ,NMXOTP ) , KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP ) , KCMREPL (NMXOCT ,NMXOTP )

     & ,KOGLOCMA(NMXGICML       )

     & ,KIRWOCMA(NMXROCML       )

     & ,KTABLE  (NMXROWS        )

     & ,KSATIDS (NMXSATS        ) , KNOSATOB(NMXSATS       ) 

!-----------------------------------------------------------------------

#include "stmfun.h"

!*       1.             PRESET
!                       ------


!*          1.0         OUTPUT TIME SLOT

      ISLOT = 1

!*          1.1         PRESET:
!                       1. INEXTOCL= LOCAL NEXT OLD CMA OBS. MES. NO.

      INEXTOCL= 1
!*
!-----------------------------------------------------------------------

!        2.             READ OLD CMA OBS. REPORT IN
!                       ---------------------------


!*          2.0         PRESET TIME SLOT/OLD CMA OBS. FILE PASS

      IPASSSL = 0

!*          2.1         LOOP OVER 6HR TIME SLOTS

 210  CONTINUE
      IPASSSL = IPASSSL + 1
      IF(IPASSSL.GT.NO6HTSL )               GO TO 7

      IPASSFL = 0

      IOBRWS  = 0

      LLEND   = .FALSE.

!*          2.2         LOOP OVER OLD CMA OBS. FILES PER TIME SLOT

 220  CONTINUE
      IPASSFL  = IPASSFL + 1
      IF(IPASSFL.GT.NOCFPTS)               GO TO 210

      IOBRWS  = 0

      LLEND   = .FALSE.

      LLTABLE = .FALSE.

!*          2.3         GET NEXT ROW OF OLD CMA OBS.

 230  CONTINUE
      IOBRWS   = IOBRWS + 1
      IF(IOBRWS.GT.NLATM+1)                GO TO 6
      LLEMPTY  = .FALSE.
      CALL GETIOCMR(PIRWOCMA,KIRWOCMA,KTABLE ,IOBRWS ,
     &              IPASSSL ,IPASSFL ,LLTABLE,LLEMPTY )  
      IF(LLEMPTY)                          GO TO 230

!*          2.3.1       START ADDRESS

      INCREM   = NINLEN

!*          2.3.2       ROW LENGTH

      ILNARR   = KIRWOCMA(INCREM)

!*          2.4         LOOP OVER ROW REPORTS

 240  CONTINUE
      IF(INCREM.GE.ILNARR)                GO TO 230

!*          2.4.1       COPY SINGLE REPORT

      DO JCOPY = 1 , KIRWOCMA(INCREM+NOCMRLN)
        KOCMAREP(JCOPY) = KIRWOCMA(INCREM+JCOPY)
      ENDDO

!*          2.5         OBS./CODE TYPE AND THEIR MAPPING

      IOOBTYP = KOCMAREP(NOCMOTP)
      IAUX    = KOCMAREP(NOCMITY) / 1000
      IOCDTYP = KOCMAREP(NOCMITY) - IAUX*1000
      CALL CMOCTMAP('CODETOSQ',NOUT,IOOBTYP,IOCDTYP,IOOTSQN,IOCDSQN)

!*          2.6         UPDATE OLD CMA OBS. PROCESSED COUNTER

      KOCMPROR(IOCDSQN ,IOOTSQN ) = KOCMPROR(IOCDSQN ,IOOTSQN ) + 1

!*          2.7         CHECK IF OBS. WANTED

      ZLAT     = POCMAREP(NOCMLAT) * RDEGREE
      ZLON     = POCMAREP(NOCMLON) * RDEGREE
      LLREMOVE = .FALSE.
      CALL REPSEL(LLREMOVE,IOOBTYP,IOCDTYP,ZLAT,ZLON)
      IF(LLREMOVE)                                     GO TO 5
!*
!-----------------------------------------------------------------------

!        3.             PROCESS INPUT OLD CMA OBS. REPORTS
!                       ----------------------------------


!*          3.0         PRESET

      LLMESAGE = .FALSE.
      LLTAKEN  = .FALSE.
      IREPLEN  = 0

!*          3.0.1       GET CMA HEADER LENGTH

      IHEADFL  = 0
      IHEADOL  = 0
      IHEADERL = IHEADFL + IHEADOL
      CALL GETHEADL(IOOBTYP,IOCDTYP,IOOTSQN ,IOCDSQN ,
     &              IHEADFL,IHEADOL,IHEADERL          )

!*          3.0.2       GET CMA BODY ENTRY LENGTH

      IBODYEFL = 0
      IBODYERL = 0
      IBODYETL = 0
      IBODYEL  = IBODYEFL + IBODYERL + IBODYERL
      CALL GETBODYL(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &              IBODYEFL,IBODYERL,IBODYETL,IBODYEL  )

!*          3.0.3       UPDATE PROCESSED CMA's COUNTER

      KCMPROR(IOCDSQN ,IOOTSQN ) = KCMPROR(IOCDSQN ,IOOTSQN ) + 1

!*          3.1         SYNOP

      IF(IOOBTYP.EQ.NSYNOP)          THEN
        CALL OCMSYIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.2         AIREP

      ELSEIF(IOOBTYP.EQ.NAIREP)     THEN
        CALL OCMAIIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.3         SATOB

      ELSEIF(IOOBTYP.EQ.NSATOB)     THEN
        CALL OCMSBIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.4         DRIBU

      ELSEIF(IOOBTYP.EQ.NDRIBU)     THEN
        CALL OCMDRIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.5         TEMP

      ELSEIF(IOOBTYP.EQ.NTEMP )     THEN
        CALL OCMTEIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.6         PILOTS

      ELSEIF(IOOBTYP.EQ.NPILOT)     THEN
        CALL OCMPIIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.7         SATEM(TOVS), TREAT SSMI DATA AS SATEM
!                       (ASSUMPTION IS THAT SSMI DATA ARE SIMULATED)

      ELSEIF(IOOBTYP.EQ.NSATEM)     THEN
        IF(IOCDTYP.EQ.NSTMCD.OR.
     &   IOCDTYP.EQ.NSTOVS    )      THEN
          CALL OCMSTIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &     POCMAREP,KOCMAREP,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &     PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )
        ELSEIF(IOCDTYP.EQ.NGTHR2.OR.
     &   IOCDTYP.EQ.NGTHR1    ) THEN
          CALL OCMRAIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &     POCMAREP,KOCMAREP,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &     PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )
        ELSEIF(IOCDTYP.EQ.NSSMI )     THEN
          CALL OCMSTIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &     POCMAREP,KOCMAREP,
     &     LLMESAGE,LLTAKEN,
     &     PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &     PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &     PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &     IBODYETL )
        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCANOCMA'')')
          WRITE(NOUT,'('' NOT EXPECTING OLD CMA CODE TYPE'')')
          WRITE(NOUT,'('' OLD CMA CODE TYPE: '',I10)') IOOBTYP
          CALL ENDRUN
        ENDIF

!*          3.8         PAOB

      ELSEIF(IOOBTYP.EQ.NPAOB )     THEN
        CALL OCMPAIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.9         SCAT

      ELSEIF(IOOBTYP.EQ.NSCATT)     THEN
        CALL OCMSCIN(IOOBTYP ,IOCDTYP ,IOOTSQN ,IOCDSQN ,
     &   POCMAREP,KOCMAREP,
     &   LLMESAGE,LLTAKEN,
     &   PREPORT ,KREPORT,IREPLEN,KREPSQN,
     &   PHEADER ,KHEADER,IHEADERL,IHEADFL ,IHEADOL ,
     &   PBODYE  ,KBODYE ,IBODYEL ,IBODYEFL,IBODYERL,
     &   IBODYETL )

!*          3.10        RAW RADIANCES

      ELSEIF(IOOBTYP.EQ.NRARAD)     THEN

!*          3.11        UNKNOWN OLD CMA OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCANOCMA'')')
        WRITE(NOUT,'('' UNKNOWN OLD CMA OBS. TYPE'')')
        WRITE(NOUT,'('' OLD CMA TYPE: '',I10)') IOOBTYP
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

      KOCMREPE(IOCDSQN ,IOOTSQN ) = KOCMREPE(IOCDSQN ,IOOTSQN ) + 1
      KCMREPE (IOCDSQN ,IOOTSQN ) = KCMREPE (IOCDSQN ,IOOTSQN ) + 1
      IF(IREPLEN.GT.KMXCMARL)      THEN
        KMXCMARL = IREPLEN
      ENDIF

!*          4.1.2       TOTAL LENGTH OF CMA REPORTS

      KCMREPL(IOCDSQN ,IOOTSQN ) = KCMREPL(IOCDSQN ,IOOTSQN ) +
     &                             IREPLEN

!*          4.1.3       UPDATE SAT. ID./COUNTERS, BUT NOT FOR
!                       SSMI (ASSUMED TO BE SIMULATED)

      IF(IOOBTYP.EQ.NSATEM)      THEN
        IF(IOCDTYP.NE.NSSMI )      THEN
          CALL INT2CHAR(CLSATID,KREPORT(NCMSID ),1,8,8)
          READ (CLSATID,'(I8)') ISATID
          DO JSAT = 1 , NMXSATS
            IF(KSATIDS(JSAT).NE.0)           THEN
              IF(ISATID.EQ.KSATIDS(JSAT))      THEN
                KNOSATOB(JSAT) = KNOSATOB(JSAT) + 1
                GO TO 414
              ENDIF
            ENDIF
          ENDDO

          DO JSAT = 1 , NMXSATS
            IF(     KSATIDS(JSAT).EQ.0)      THEN
              KSATIDS (JSAT) = ISATID
              KNOSATOB(JSAT) = KNOSATOB(JSAT) + 1
              GO TO 414
            ENDIF
          ENDDO

          WRITE(NOUT,'(''0ERROR IN SUBROUTINE SCANOCMA'')')
          WRITE(NOUT,'('' TOO MANY SATELLITES'')')
          DO JSAT = 1 , NMXSATS
            WRITE(NOUT,'('' SATELLITE: '',I2,'' ID: '',I4)')
     &                   JSAT,KSATIDS(JSAT)
          ENDDO
          WRITE(NOUT,'('' UNEXPECTED ID : '',I4)') ISATID
          CALL ENDRUN
        ENDIF
      ENDIF

!*          4.1.4       IS THIS CMA REPORT TO BE PRINTED OUT

 414  CONTINUE
      IF(LOPRCMA )            THEN
        CALL RETCMA (KREPORT ,PREPORT ,IREPLEN,KCMREPR)
        CALL RETOCMA(KOCMAREP,POCMAREP)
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
      ILEN    = KOCMAREP(NOCMRLN)
      INCREM  = INCREM + ILEN
      GO TO 240 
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
      END SUBROUTINE SCANOCMA
