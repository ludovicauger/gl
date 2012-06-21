      SUBROUTINE MAKECMA

!**** SUBROUTINE MAKECMA - MAKE CMA

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        MASTER ROUTINE FOR CMA CREATION

!**   INTERFACE
!     ---------

!        MAKECMA IS CALLED BY PROGRAM AAOBSPRO

!     METHOD
!     ------

!        FIRST PRESET (LIKE I/O DEVICE, VARIABLE NUMBERS ETC.) IS DONE.
!     THEN BRANCHING OFF TAKES PLACE DEPENDING IF IT IS MPP OR SINGLE
!     TASK RUN.

!     EXTERNALS
!     ---------

!        SUIOD    - DEFINE I/O DEVICE NUMBERS
!        DEFRUN   - DEFINE RUN
!        SETCOM   - PRESET COMMON VARIABLES FOR MAKE CMA
!        SUNUMC   - SET NUMERICAL CONSTANTS
!        SULIM    - SET LIMITS
!        SUVNMB   - SET VARIABLE NUMBERS
!        SUCOCTP  - SET CMA OBS./CODE TYPES
!        SUBOCTP  - SET BUFR OBS./CODE TYPES
!        SUEVENTS - DEFINE EVENTS
!        SUFLTXT  _ DEFINE FLAGS
!        SUCODES  - DEFINE CODES
!        SUERROR  - DEFINE OBS./PERSISTENCE ERRORS
!        SUSATID  - DEFINE SATELLITE ID's
!        SUSATRET - DEFINE SATELLITE RETRIEVALS
!        SETBUFR  - DEFINE BUFR RELATED PARAMETERS
!        SUSIM    - DEFINE SIMULATED OBS. RELATED PARAMETERS
!        SUCMA    - DEFINE CMA RELATED PARAMETERS
!        SUOCMA   - DEFINE OLD CMA RELATED PARAMETERS
!        INIERSCA - INITIALISE SCAT. PROCESSING
!        INISSMIP - INITIALISE SSMI PROCESSING
!        BUPRQ    - BUFR SOFTWARE PRESET
!        PREAMB   - PRINT RUN DESCRIPTIONS
!        MKCMAMPP - MPP MAKE CMA
!        MKCMASIN - SINGLE TASK MAKE CMA

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP     ,LADJMER
      USE PARBUFR  , ONLY : JPMXGRBL ,JPMXBOT  ,JPMXBST  ,JPX6HTSL
      USE COMBUFR  , ONLY : NMXGIBUL ,NMXBR    ,NPBFLI   ,NPSUP    ,
     &            NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,
     &            NPKEY    ,NPELEM   ,NPVALS   ,NPCVALS  ,LBIGVALU ,
     &            LSPEEDUP ,LIBUFMER ,LOBUFMER
      USE PARCMA   , ONLY : JPMXGICL ,JPMXOTP  ,JPMXOCT  ,JPXSATS
      USE YOMCMA   , ONLY : NMXGRCML ,NMXBEL   ,NMXHEL   ,NMXCRL   ,
     &            NMXDCL   ,LOCMAMER
      USE PAROCMA  , ONLY : JPXROCML ,JPXOCMRL ,JPMXROWS
      USE YOMOCMA  , ONLY : LOCMAF
      USE YOMSIM   , ONLY : LSIMULF  ,NMXGISML ,NMXGRSML ,NMXSRL
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE YOMMKCMA , ONLY : LSCATINT
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI
      USE YOMIOD   , ONLY : NOUT
#ifdef PARAL
      USE YOMMPP   , ONLY : NPROC    ,NPROC
#endif

#include "implic.h"
      CHARACTER*64
!    1 CLNAMES(JPELEM )
!-   change it to automatic array
     & CLNAMES(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*24
!    1 CLUNITS(JPELEM )
!-   change it to automatic array
     & CLUNITS(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*80
!    1 CLVALS (JPCVALS)
!-   change it to automatic array
     & CLVALS (NPCVALS)

!-----------------------------------------------------------------------

      REAL
!    1 ZVALUES (JPVALS  )  ,  ZBUFREP (JPBFLI  )  ,  ZBUFSPL(JPBFLI  )
!-   change it to automatic array
     & ZVALUES (NPVALS  )  ,  ZBUFREP (NPBFLI  )  ,  ZBUFSPL(NPBFLI  )

!    1,ZSIMREP (JPMXISRL)
!--   Modified to be an automatic array with JPMXISRL => NMXSRL
     & ,ZSIMREP (NMXSRL  )

     & ,ZOCMAREP(JPXOCMRL)

!    1,ZOREPORT(JPMXOCRL)  ,  ZOHEADER(JPMXOCHL)  ,  ZOBODYE(JPMXOCBL)
!    2,ZOCMDDR1(JPMXOCDL)  ,  ZOCMDDR2(JPMXOCDL)
!--   Modified to be automatic arrays
     & ,ZOREPORT(NMXCRL  )  ,  ZOHEADER(NMXHEL  )  ,  ZOBODYE(NMXBEL  )
     & ,ZOCMDDR1(NMXDCL  )  ,  ZOCMDDR2(NMXDCL  )

!    1,ZOGLOCMA(JPMXGRCL)
!--   Modified to be an automatic array with JPMXGRCL => NMXGRCML
     & ,ZOGLOCMA(NMXGRCML)

     & ,ZOGLOBUF(JPMXGRBL)  ,  ZIGLOBUF(JPMXGRBL)

!    1,ZIGLOSIM(JPMXGRSL)
!--   Modified to be an automatic array with JPMXGRSL => NMXGRSML
     & ,ZIGLOSIM(NMXGRSML)

     & ,ZIRWOCMA(JPXROCML)

!-----------------------------------------------------------------------

      INTEGER
!    1 IBUFREP (JPBFLI  )  ,  IBUFSPL (JPBFLI  )
!    2,ISUP    (JPSUP   )  ,  ISEC0   (JPSEC0  )  ,  ISEC1  (JPSEC1  )
!    3,ISEC2   (JPSEC2  )  ,  ISEC3   (JPSEC3  )  ,  ISEC4  (JPSEC4  )
!    4,IKEY    (JPKEY   )
!-   change it to automatic arrays
     & IBUFREP (NPBFLI  )  ,  IBUFSPL (NPBFLI  )
     & ,ISUP    (NPSUP   )  ,  ISEC0   (NPSEC0  )  ,  ISEC1  (NPSEC1  )
     & ,ISEC2   (NPSEC2  )  ,  ISEC3   (NPSEC3  )  ,  ISEC4  (NPSEC4  )
     & ,IKEY    (NPKEY   )

!    1,ITDLST  (JPELEM  )  ,  ITDEXP  (JPELEM  )
!-   change it to automatic arrays
     & ,ITDLST  (NPELEM  )  ,  ITDEXP  (NPELEM  )

!    1,ISIMREP (JPMXISRL)
!--   Modified to be an automatic array with JPMXISRL => NMXSRL
     & ,ISIMREP (NMXSRL  )

     & ,IOCMAREP(JPXOCMRL)

!    1,IOREPORT(JPMXOCRL)  ,  IOHEADER(JPMXOCHL)  ,  IOBODYE(JPMXOCBL)
!    2,IOCMDDR1(JPMXOCDL)  ,  IOCMDDR2(JPMXOCDL)
!--   Modified to be automatic arrays
     & ,IOREPORT(NMXCRL  )  ,  IOHEADER(NMXHEL  )  ,  IOBODYE(NMXBEL  )
     & ,IOCMDDR1(NMXDCL  )  ,  IOCMDDR2(NMXDCL  )

     & ,IOGLOCMA(JPMXGICL)

!    1,IOGLOBUF(JPMXGIBL)  ,  IIGLOBUF(JPMXGIBL)
!--   Modified to be an automatic array with JPMXGIBL => NMXGIBUL
     & ,IOGLOBUF(NMXGIBUL)  ,  IIGLOBUF(NMXGIBUL)

!    1,IIGLOSIM(JPMXGISL)
!--   Modified to be an automatic array with JPMXGRSL => NMXGISML
     & ,IIGLOSIM(NMXGISML)

     & ,IIRWOCMA(JPXROCML)

!    1,IIBUFMEL(JPMXBR  )  ,  IOBUFMEL(JPMXBR  )
!--   Modified to be an automatic array with JPMXBR => NMXBR
     & ,IIBUFMEL(NMXBR   )  ,  IOBUFMEL(NMXBR   )

     & ,IBUPROR (JPMXBST,JPMXBOT)
     & ,IBUREPE (JPMXBST,JPMXBOT)
     & ,IBUREPR (JPMXBST,JPMXBOT)

     & ,ISIPROR (JPMXOCT,JPMXOTP)
     & ,ISIREPE (JPMXOCT,JPMXOTP)

     & ,IOCMPROR(JPMXOCT,JPMXOTP)
     & ,IOCMREPE(JPMXOCT,JPMXOTP)

     & ,ICMPROR (JPMXOCT,JPMXOTP)
     & ,ICMREPE (JPMXOCT,JPMXOTP)
     & ,ICMREPR (JPMXOCT,JPMXOTP)
     & ,ICMREPL (JPMXOCT,JPMXOTP)

     & ,ITABLE  (JPMXROWS       )

     & ,ISATIDS (JPXSATS        ) , INOSATOB(JPXSATS)

!-----------------------------------------------------------------------

#ifdef OCMA
      EQUIVALENCE
!    1 (ZBUFREP (1),IBUFREP (1)) , (ZBUFSPL (1),IBUFSPL (1))
!    2,(ZIGLOBUF(1),IIGLOBUF(1)) , (ZOGLOBUF(1),IOGLOBUF(1))

!    1,(ZIGLOSIM(1),IIGLOSIM(1))
!    2 (ZSIMREP (1),ISIMREP (1))

     & (ZIRWOCMA(1),IIRWOCMA(1))
     & ,(ZOCMAREP(1),IOCMAREP(1))

!    1,(ZOREPORT(1),IOREPORT(1))
!    2,(ZOHEADER(1),IOHEADER(1))
!    3,(ZOBODYE (1),IOBODYE (1))
!    4,(ZOCMDDR1(1),IOCMDDR1(1))
!    5,(ZOCMDDR2(1),IOCMDDR2(1))
!    6,(ZOGLOCMA(1),IOGLOCMA(1))
#endif

!-----------------------------------------------------------------------

#ifdef PARAL
#endif
!-----------------------------------------------------------------------

#include "stmfun.h"
#ifdef PARAL
!*

!**      0.             Check LMPP-flag consistency
!                       ---------------------------

      if ( .not. LMPP .and. nproc .gt. 1 ) then
        WRITE(NOUT,'(''0SUBROUTINE MAKECMA;'',
     &   '' LMPP-flag inconsistent with NPROC'')')
        WRITE(NOUT,*) 'LMPP=',LMPP,'  NPROC=',nproc
        call endrun
      endif
#endif
!*
!-----------------------------------------------------------------------

!        1.             INITIALISE COMMON VARIABLES
!                       ---------------------------

      CLRUN = 'MAKE CMA'

!*          1.1         DEFINE I/O DEVICE NUMBERS

!     CALL SUIOD  (CLRUN)

!*          1.2         DEFINE NUMERICAL CONSTANTS

!     LLRNAML = .TRUE.
!     CALL SUNUMC(NOUT,LLRNAML)

!*          1.3         PRESET COMMON VARIABLES

!     CALL SETCOM (CLRUN)

!*          1.4         DEFINE RUN

!     CALL DEFRUN (CLRUN)
#ifdef PARAL

!*          1.4.1       Activate LIBUFMER/LOBUFMER/LOCMAMER options in MPP RUN

      CALL memory_usage(NOUT,'@MAKECMA',0,0)
!--      if (LMPP) then
      if (LADJMER) then
        LIBUFMER = .true.      ! Since we have enough memory now; see PREPROC_MPP_MAKECMA
        LOBUFMER = .false.     ! Due to the unknown data sizes in advance, we use I/O
        LOCMAMER = .false.     ! Due to the unknown data sizes in advance, we use I/O
      endif
      if (LMPP) then
        DO JSIM = 1 , JPX6HTSL
          LSIMULF(JSIM) = .false.
        ENDDO
        LOCMAF=.false.
      endif
#endif

!*          1.5         DEFINE VARIOUS LIMITS

      CALL SULIM

!*          1.6         DEFINE VARIABLE NUMBERS

      CALL SUVNMB(NOUT)

!*          1.7         DEFINE LEVEL/LAYER STRUCTURES

      CALL SULEVLAY

!*          1.8         DEFINE OBS./CODE TYPES


!*          1.8.1       CMA

      CALL SUCMOCTP(NOUT)

!*          1.8.2       BUFR

      CALL SUBUOCTP(NOUT)

!*          1.9         DEFINE EVENTS

      CALL SUEVENTS(NOUT)

!*          1.10        DEFINE FLAGS

      CALL SUFLTXT(NOUT)

!*          1.11        DEFINE CODES

      CALL SUCODES

!*          1.12        DEFINE BUFR RELATED PARAMETERS

      CALL SETBUFR(NOUT)

!*          1.13        DEFINE SIMULATED OBS. RELATED PARAMETERS

      CALL SUSIM

!*          1.14        DEFINE CMA RELATED PARAMETERS

      CALL SUCMA(LINCREM,LCANARI,NMDI)

!*          1.15        DEFINE OLD CMA RELATED PARAMETERS

      IF(LOCMAF)      THEN
        CALL SUOCMA(CLRUN)
      ENDIF  

!*          1.16        DEFINE OBS./PERSISTENCE ERRORS

      CALL SUERRORS

!*          1.17        DEFINE SATELLITE ID's AND RETRIEVAL TYPES

      CALL SUSATID
      CALL SUSATRET

!*          1.18        INITIALISE SCAT. RETREIVAL

      IF(LSCATINT)    THEN
        CALL INIERSCA
      ENDIF

!*          1.19        INITIALISE SSMI PROCESSING

      CALL INISSMIP

!*          1.20        INITIALISE BUFR SOFTWARE:
!                       1. BIG VALUES TO BE PACKED AS BUFR MISSING
!                          IND. MINUS 1
!                       2. SOFTWARE SPEEDUP BY REMEBERING PREVIOUS
!                          REPORT
!                       3. NEW KEY OPTION (NOT USED BY US; SET TO 0)

      IBIGVALU = 0
      IF(.NOT.LBIGVALU)   IBIGVALU = 1
      ISPEEDUP = 0
      IF(.NOT.LSPEEDUP)   ISPEEDUP = 1
      INEWKEY  = 0
      CALL BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY)
!*
!-----------------------------------------------------------------------

!        2.             PRINT RUN DESCRIPTION
!                       ---------------------

      CALL PREAMB(CLRUN)
!*
!-----------------------------------------------------------------------

!        3.             BRANCH OFF
!                       ----------


!*          3.1         MPP RUN

      IF(LMPP     )      THEN
#ifndef PARAL
        WRITE(NOUT,'(''0MAKECMA; MPP OPTION NOT AVAILABLE'')')
        CALL ENDRUN
#endif
        CALL MKCMAMPP(CLRUN,
     &   IBUFREP ,ZBUFREP ,IBUFSPL ,ZBUFSPL ,
     &   ISUP    ,ISEC0   ,ISEC1   ,ISEC2   ,ISEC3   ,
     &   ISEC4   ,IKEY    ,ITDLST  ,ITDEXP  ,
     &   ZVALUES ,CLNAMES ,CLUNITS ,CLVALS  ,
     &   ZIGLOBUF,IIGLOBUF,IIBUFMEL,
     &   ZOGLOBUF,IOGLOBUF,IOBUFMEL,
     &   IBUPROR ,IBUREPE ,IBUREPR ,
     &   ZIGLOSIM,IIGLOSIM,ISIMREP ,ZSIMREP ,
     &   ISIPROR ,ISIREPE ,
     &   ZIRWOCMA,IIRWOCMA,IOCMAREP,ZOCMAREP,ITABLE  ,
     &   IOCMPROR,IOCMREPE,
     &   ZOCMDDR1,ZOCMDDR2,
     &   IOCMDDR1,IOCMDDR2,
     &   ZOREPORT,ZOHEADER,ZOBODYE ,
     &   IOREPORT,IOHEADER,IOBODYE ,
     &   ZOGLOCMA,IOGLOCMA,
     &   ICMPROR ,ICMREPE ,ICMREPR ,ICMREPL ,
     &   ISATIDS ,INOSATOB                            )

!*          3.2         NON-MPP RUN

      ELSE
        CALL MKCMASIN(CLRUN,
     &   IBUFREP ,ZBUFREP ,IBUFSPL ,ZBUFSPL ,
     &   ISUP    ,ISEC0   ,ISEC1   ,ISEC2   ,ISEC3   ,
     &   ISEC4   ,IKEY    ,ITDLST  ,ITDEXP  ,
     &   ZVALUES ,CLNAMES ,CLUNITS ,CLVALS  ,
     &   ZIGLOBUF,IIGLOBUF,IIBUFMEL,
     &   ZOGLOBUF,IOGLOBUF,IOBUFMEL,
     &   IBUPROR ,IBUREPE ,IBUREPR ,
     &   ZIGLOSIM,IIGLOSIM,ISIMREP ,ZSIMREP ,
     &   ISIPROR ,ISIREPE ,
     &   ZIRWOCMA,IIRWOCMA,IOCMAREP,ZOCMAREP,ITABLE  ,
     &   IOCMPROR,IOCMREPE,
     &   ZOCMDDR1,ZOCMDDR2,
     &   IOCMDDR1,IOCMDDR2,
     &   ZOREPORT,ZOHEADER,ZOBODYE ,
     &   IOREPORT,IOHEADER,IOBODYE ,
     &   ZOGLOCMA,IOGLOCMA,
     &   ICMPROR ,ICMREPE ,ICMREPR ,ICMREPL ,
     &   ISATIDS ,INOSATOB                            )
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

      RETURN
      END SUBROUTINE MAKECMA
