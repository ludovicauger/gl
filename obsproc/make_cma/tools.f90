      SUBROUTINE TOOLS

!**** SUBROUTINE TOOLS - STARTUP OF VARIOUS TOOLS

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        MASTER ROUTINE FOR TOOLS

!**   INTERFACE
!     ---------

!        TOOLS IS CALLED BY PROGRAM AAOBSPRO

!     METHOD
!     ------

!        FIRST PRESET IS DONE. AFTER WHICH AN APPROPIRIATE TOOL OPTION
!     IS CALLED. AND FINALLY RUN IS FINISHED OFF.

!     EXTERNALS
!     ---------

!        SUIOD    - DEFINE I/O DEVICE NUMBERS
!        DEFRUN   - DEFINE RUN
!        SETCOM   - PRESET COMMON VARIABLES FOR MAKE CMA
!        SUNUMC   - SET NUMERICAL CONSTANTS
!        SUCODES  - DEFINE CODES
!        SULIM    - SET LIMITS
!        SUCOCTP  - SET CMA OBS./CODE TYPES
!        SUBOCTP  - SET BUFR OBS./CODE TYPES
!        SETBUFR  - DEFINE BUFR RELATED PARAMETERS
!        SUCMA    - DEFINE CMA RELATED PARAMETERS
!        INICONV  - INIT. PROCESSING OF INPUT BUFR (CONV. OBS.) FILE
!        INITOVS  - INIT. PROCESSING OF INPUT BUFR TOVS FILE
!        INIERS   - INIT. PROCESSING OF INPUT ERS BUFR FILE
!        INISIM   - INIT. PROCESSING OF INPUT SIMULATED OBS. FILE
!        PREAMB   - PRINT RUN DESCRIPTIONS
!        IRETBUFR - BUFR RETREIVAL/PRINTING
!        IRETCMA  - CMA RETREIVAL/PRINTING
!        ICONVERG - CONVERGENCE TEST
!        CONVSTA  - CONVERGENCE TEST STATISTICS
!        ISPLITR  - BUFR REPORT SPLITTING
!        IOHAT    - IO
!        BUFRSTA  - BUFR STATISTICS
!        CMASTA   - CMA STATISTICS

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE PARBUFR  , ONLY : JPMXGRBL ,JPMXBOT  ,JPMXBST
      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXBR    ,
     &            NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,
     &            NPCVALS  ,LCONVF   ,LTOVSF   ,LATOVF   ,LSCATF   ,
     &            LSSMIF   ,LGEOSF   ,LAUXBF   ,LBIGVALU ,LSPEEDUP ,
     &            LBIGVALUE
      USE PARCMA   , ONLY : JPMXGICL ,JPMXICDL ,JPMXOTP  ,JPMXOCT  ,
     &            JPMXUP   ,JPMXVAR  ,JPMXTOCH
      USE YOMCMA   , ONLY : NMXGRCML ,NMXOTP   ,NMXOCT   ,NMXBEL   ,
     &            NMXHEL   ,NMXCRL   ,NMXDCL
      USE YOMSIM   , ONLY : NMXGISML ,NMXGRSML ,NMXSRL   ,NMXSRLB
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE COMTOOLS , ONLY : LBUFTOOL ,LSPLITR  ,LBUGDE   ,LBUGEN   ,
     &            LBUGKY   ,LBUGRE   ,LCMATOOL ,LSIMTOOL ,LSIMCONV
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,LOPRBUFR ,LCONVER
      USE PARLVLY  , ONLY : JPMXSTLV
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*64
!    1 CLNAMES(JPELEM )
     & CLNAMES(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*24
!    1 CLUNITS(JPELEM )
     & CLUNITS(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*80
!    1 CLVALS (JPCVALS)
     & CLVALS (NPCVALS)

!-----------------------------------------------------------------------

      REAL
!    1 ZVALUES (JPVALS  )  ,   ZBUFREP (JPBFLI  )
     & ZVALUES (NPVALS  )  ,   ZBUFREP (NPBFLI  )

!    1,ZREPORT (JPMXICRL)  ,   ZHEADER (JPMXICHL)  ,  ZBODYE(JPMXICBL)
!    2,ZCMDDR1 (JPMXICDL)  ,   ZCMDDR2 (JPMXICDL)
!--   Modified to be automatic arrays
     & ,ZREPORT (NMXCRL  )  ,   ZHEADER (NMXHEL  )  ,  ZBODYE(NMXBEL  )
     & ,ZCMDDR1 (NMXDCL  )  ,   ZCMDDR2 (NMXDCL  )

!    1,ZIGLOCMA(JPMXGRCL)
!--   Modified to be an automatic array with JPMXGRCL => NMXGRCML@yomcma.h
     & ,ZIGLOCMA(NMXGRCML)

     & ,ZIGLOBUF(JPMXGRBL)  ,   ZOGLOBUF(JPMXGRBL)

!-----------------------------------------------------------------------

      REAL

!    1 ZIGLOSIM(JPMXGRSL)
!--   Modified to be an automatic array with JPMXGRSL => NMXGRSML
     & ZIGLOSIM(NMXGRSML)

!    1,ZSIMREP (JPMXISRL)
!--   Modified to be an automatic array with JPMXISRL => NMXSRL
     & ,ZSIMREP (NMXSRL  ) , ZSIMREPO(NMXSRLB)

!-----------------------------------------------------------------------

      INTEGER
!    1 IBUFREP (JPBFLI  )
!    2,ISUP    (JPSUP   ) , ISEC0  (JPSEC0  ) , ISEC1 (JPSEC1  )
!    3,ISEC2   (JPSEC2  ) , ISEC3  (JPSEC3  ) , ISEC4 (JPSEC4  )
!    4,IKEY    (JPKEY   )
     & IBUFREP (NPBFLI  )
     & ,ISUP    (NPSUP   ) , ISEC0  (NPSEC0  ) , ISEC1 (NPSEC1  )
     & ,ISEC2   (NPSEC2  ) , ISEC3  (NPSEC3  ) , ISEC4 (NPSEC4  )
     & ,IKEY    (NPKEY   )

!    1,ITDLST  (JPELEM  ) , ITDEXP (JPELEM  )
     & ,ITDLST  (NPELEM  ) , ITDEXP (NPELEM  )

!    1,IREPORT (JPMXICRL) , IHEADER(JPMXICHL) , IBODYE(JPMXICBL)
!    2,ICMDDR1 (JPMXICDL) , ICMDDR2(JPMXICDL)
!--   Modified to be automatic arrays
     & ,IREPORT (NMXCRL  ) , IHEADER(NMXHEL  ) , IBODYE(NMXBEL  )
     & ,ICMDDR1 (NMXDCL  ) , ICMDDR2(NMXDCL  )

     & ,IBUPROR (JPMXBST,JPMXBOT) , IBUREPE (JPMXBST,JPMXBOT)
     & ,IBUREPR (JPMXBST,JPMXBOT)

     & ,IBUREPC (JPMXBST,JPMXBOT) , IBUREPS (JPMXBST,JPMXBOT)

     & ,ICMPROR (JPMXOCT,JPMXOTP) , ICMREPE (JPMXOCT,JPMXOTP)
     & ,ICMREPR (JPMXOCT,JPMXOTP) , ICMREPL (JPMXOCT,JPMXOTP)

     & ,IIGLOCMA(JPMXGICL       )

!    1,IIGLOBUF(JPMXGIBL       ) , IOGLOBUF(JPMXGIBL       )
!--   Modified to be an automatic array with JPMXGIBL => NMXGIBUL@combufr.h
     & ,IIGLOBUF(NMXGIBUL       ) , IOGLOBUF(NMXGIBUL       )

!    1,IIBUFMEL(JPMXBR         ) , IOBUFMEL(JPMXBR         )
!--   Modified to be an automatic array with JPMXBR => NMXBR@combufr.h
     & ,IIBUFMEL(NMXBR          ) , IOBUFMEL(NMXBR          )

      INTEGER
     & ICOIN   (JPMXUP,JPMXOTP                  )
     & ,ICOFAIL (JPMXUP,JPMXOTP                  )
     & ,ICVLIN  (JPMXUP,JPMXOTP ,JPMXVAR,JPMXSTLV)
     & ,ICVLFAIL(JPMXUP,JPMXOTP ,JPMXVAR,JPMXSTLV)
     & ,ICCIN   (JPMXUP,                 JPMXTOCH)
     & ,ICCFAIL (JPMXUP,                 JPMXTOCH)

!-----------------------------------------------------------------------

      INTEGER
!    1 IIGLOSIM(JPMXGISL)
!--   Modified to be an automatic array with JPMXGRSL => NMXGISML
     & IIGLOSIM(NMXGISML)

!    1,ISIMREP (JPMXISRL)
!--   Modified to be an automatic array with JPMXISRL => NMXSRL
     & ,ISIMREP (NMXSRL  ) , ISIMREPO(NMXSRLB)

     & ,ISIPROR (JPMXOCT,JPMXOTP)
     & ,ISIREPE (JPMXOCT,JPMXOTP)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZREPORT (1),IREPORT (1)) 
!    2,(ZHEADER (1),IHEADER (1))
!    3,(ZBODYE  (1),IBODYE  (1))
!    4 (ZCMDDR1 (1),ICMDDR1 (1))
!    5,(ZCMDDR2 (1),ICMDDR2 (1))
!    6,(ZIGLOCMA(1),IIGLOCMA(1))
!    7 (ZBUFREP (1),IBUFREP (1))
!    8,(ZIGLOBUF(1),IIGLOBUF(1))
!    9,(ZOGLOBUF(1),IOGLOBUF(1))

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             INITIALISE COMMON VARIABLES
!                       ---------------------------

      CLRUN = 'TOOLS'

!*          1.1         DEFINE I/O DEVICE NUMBERS

!      CALL SUIOD  (CLRUN)

!*          1.2         DEFINE NUMERICAL CONSTANTS

!     LLRNAML = .TRUE.
!     CALL SUNUMC(NOUT,LLRNAML)

!*          1.3         PRESET COMMON VARIABLES

!     CALL SETCOM (CLRUN)

!*          1.4         DEFINE RUN

!     CALL DEFRUN (CLRUN)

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

!*          1.13        DEFINE CMA RELATED PARAMETERS

      CALL SUCMA(LINCREM,LCANARI,NMDI)

!*          1.14        DEFINE SIMULATED RELATED PARAMETERS

      CALL SUSIM

!*          1.15        PRINT RUN DESCRIPTION

      CALL PREAMB(CLRUN)
!*
!-----------------------------------------------------------------------

!        2.             CMA TOOLS
!                       ---------

      IF(LCMATOOL)                       THEN
        IF(LOPRCMA.AND.LCONVER)            THEN
          WRITE(NOUT,'(''0ERROR;'',
     &     '' CMA REPORT(S) PRINTING AND'',
     &     '' CONVERGENCE TEST'',
     &     '' ARE EXCLUDING EACH OTHER'')')
          CALL ENDRUN
        ENDIF

!*          2.0         TIME SLOT

        ISLOT   = 1

!*          2.1         OPEN CMA FILE GET DDRS

        ILENDDR = JPMXICDL
        INOICMAR= 0
        IIGLCMAP = 0
        CALL INICMAIO(CLRUN,ISLOT,
     &   ZCMDDR1 ,ICMDDR1 ,ZCMDDR2 ,ICMDDR2 ,ILENDDR,
     &   ZREPORT ,IREPORT ,ZIGLOCMA,IIGLOCMA,
     &   IIGLCMAP,INOICMAR                           )

        CALL CONRCD2I('DDR 1',ZCMDDR1,ICMDDR1)
        CALL CONRCD2C('DDR 1',ZCMDDR1,ICMDDR1)
        CALL CONRCD2I('DDR 2',ZCMDDR2,ICMDDR2)
        CALL CONRCD2C('DDR 2',ZCMDDR2,ICMDDR2)

!*          2.1.1       FIRST CMA DDR

        IF(LOPRCMD)     THEN
          CALL PRTDDR('DDR 1',ZCMDDR1,ICMDDR1)
        ENDIF

!*          2.1.2       SECOND CMA DDR

        IF(LOPRCMD)     THEN
          CALL PRTDDR('DDR 2',ZCMDDR2,ICMDDR2)
        ENDIF

!*          2.2         CMA REPORT PRINTING

        IF(LOPRCMA)                        THEN
          CALL IRETCMA(CLRUN   ,
     &     IREPORT ,ZREPORT ,
     &     ICMPROR ,ICMREPR ,
     &     ZIGLOCMA,IIGLOCMA,IIGLCMAP)

!*          2.2.1       PRINT STATISTICS

          CALL CMASTA ('TOOLS/RE',ICMPROR,ICMREPE,ICMREPR,ICMREPL)
        ENDIF

!*          2.3         CONVERGENCE TEST

        IF(LCONVER)                       THEN
          WRITE(NOUT,'(''0WARNING: CONVERGENCE TEST;'',
     &     '' NOT IMPLEMENTED FULLY'')')
          IF(LINCREM)                       THEN
            CALL ICONVERG(CLRUN   ,
     &       IREPORT ,ZREPORT ,
     &       ZIGLOCMA,IIGLOCMA,IIGLCMAP,
     &       ICOIN   ,ICOFAIL ,
     &       ICVLIN  ,ICVLFAIL,
     &       ICCIN   ,ICCFAIL           )

            CALL CONVSTA(ICOIN   ,ICOFAIL ,
     &       ICVLIN  ,ICVLFAIL,
     &       ICCIN   ,ICCFAIL  )
          ELSE
            WRITE(NOUT,'('' *** CAN NOT DO THE CONVERGENCE TEST;'',
     &       '' NOT AN INCREMENTAL RUN'')')
            CALL ENDRUN
          ENDIF
        ENDIF

!*          2.4         FINISH OFF CMA FILE PROCESSING

        CALL FINCMAIO(CLRUN,ISLOT)
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             BUFR TOOLS
!                       ----------

      IF(LBUFTOOL)                       THEN

!*          3.0         INITIALISE BUFR SOFTWARE/BRANCH OFF


!*          3.0.1       TIME SLOT

        ISLOT    = 1

!*          3.0.2       INITIALISE BUFR SOFTWARE/BRANCH OFF

        IBIGVALU = 0
        IF(.NOT.LBIGVALU )   IBIGVALU = 1
        IBIGVALUE= 0
        IF(     LBIGVALUE)   IBIGVALUE= 1
        ISPEEDUP = 0
        IF(.NOT.LSPEEDUP )   ISPEEDUP = 1
        INEWKEY  = 0
        IDUMMY1  = 0
        IDUMMY2  = 0
        IDUMMY3  = 0
        IDUMMY4  = 0
!       CALL BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY)
        CALL BUSET(IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE,
     &             IDUMMY1 ,IDUMMY2 ,IDUMMY3,IDUMMY4   )

!*          3.0.3       BRANCH OFF

        IF(LOPRBUFR.OR.LSPLITR)            THEN

!*          3.1         INPUT OBS. FILE INIT.

          IIGLBUFP = 0
          INOIBUFM = 0

          IBUFMESO = 0
          IBUFMEEO = 0

          ICBUFMNS = 0
          ICBUFMNE = 0

          ITBUFMNS = 0
          ITBUFMNE = 0

          IATBUFMNS= 0
          IATBUFMNE= 0

          IEBUFMNS = 0
          IEBUFMNE = 0

          ISBUFMNS = 0
          ISBUFMNE = 0

          IGBUFMNS = 0
          IGBUFMNE = 0

          IABUFMNS = 0
          IABUFMNE = 0

          ISLOT    = 1

!*          3.1.1       CONVENTIONAL OBS. FILE

          ICBUFMNS = ICBUFMNS + IBUFMESO
          ICBUFMNE = ICBUFMNE + IBUFMEEO
          IF(LCONVF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'CONV OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP,
     &       IIBUFMEL,INOIBUFM,ICBUFMNS,ICBUFMNE)
            IBUFMESO = ICBUFMNE
            IBUFMEEO = ICBUFMNE
          ENDIF

!*          3.1.2       TOVS FILE

          ITBUFMNS = ITBUFMNS + IBUFMESO
          ITBUFMNE = ITBUFMNE + IBUFMEEO
          IF(LTOVSF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'TOVS OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP,
     &       IIBUFMEL,INOIBUFM,ITBUFMNS,ITBUFMNE)
            IBUFMESO = ITBUFMNE
            IBUFMEEO = ITBUFMNE
          ENDIF

!*          3.1.3       LEVEL-1C FILE

          IATBUFMNS= IATBUFMNS + IBUFMESO
          IATBUFMNE= IATBUFMNE + IBUFMEEO
          IF(LATOVF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'LEVEL-1C OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP ,
     &       IIBUFMEL,INOIBUFM,IATBUFMNS,IATBUFMNE)
            IBUFMESO = IATBUFMNE
            IBUFMEEO = IATBUFMNE
          ENDIF

!*          3.1.4       SCAT. FILE

          IEBUFMNS = IEBUFMNS + IBUFMESO
          IEBUFMNE = IEBUFMNE + IBUFMEEO
          IF(LSCATF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'SCAT OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP,
     &       IIBUFMEL,INOIBUFM,IEBUFMNS,IEBUFMNE)
            IBUFMESO = IEBUFMNE
            IBUFMEEO = IEBUFMNE
          ENDIF

!*          3.1.5       SSMI/TRMM FILE

          ISBUFMNS = ISBUFMNS + IBUFMESO
          ISBUFMNE = ISBUFMNE + IBUFMEEO
          IF(LSSMIF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'SSMI OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP,
     &       IIBUFMEL,INOIBUFM,ISBUFMNS,ISBUFMNE)
            IBUFMESO = ISBUFMNE
            IBUFMEEO = ISBUFMNE
          ENDIF

!*          3.1.6       GEOS FILE

          IGBUFMNS = ISBUFMNS + IBUFMESO
          IGBUFMNE = ISBUFMNE + IBUFMEEO
          IF(LGEOSF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'GEOS OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP,
     &       IIBUFMEL,INOIBUFM,IGBUFMNS,IGBUFMNE)
            IBUFMESO = IGBUFMNE
            IBUFMEEO = IGBUFMNE
          ENDIF

!*          3.1.7       INPUT AUX. FILE

          IABUFMNS = IABUFMNS + IBUFMESO
          IABUFMNE = IABUFMNE + IBUFMEEO
          IF(LAUXBF(ISLOT))      THEN
            CALL INIIBUFF(CLRUN,'AUX1 OBS',
     &       ISLOT,
     &       ZIGLOBUF,IIGLOBUF,IIGLBUFP,
     &       IIBUFMEL,INOIBUFM,IABUFMNS,IABUFMNE)
            IBUFMESO = IABUFMNE
            IBUFMEEO = IABUFMNE
          ENDIF

!*          3.1.8       DEBUG DECODER FILE

          CALL INIDEBDE(CLRUN,'WRITE')  

!*          3.1.9       DEBUG ENCODER FILE

          CALL INIDEBEN(CLRUN,'WRITE')  

!*          3.1.10      DEBUG DECODER FILE (FOR RANGE)

          CALL INIDEBRE(CLRUN,'WRITE')  
        ENDIF

!*          3.2         RETREVE AND PRINT

        IF(LOPRBUFR)                       THEN

!*          3.2.1       PRE SET


!*          3.2.1.1     BUFR ACCUMULATION ARRAYS
!                       1. IBUPROR = NO. OF PROCESSED REPORTS
!                       2. IBUREPE = NO. OF EXTRACTED REPORTS
!                       3. IBUREPR = NO. OF RETREIVED REPORTS

          DO JBOT = 1 , NMXBOT
            DO JBST = 1 , NMXBST
              IBUPROR (JBST,JBOT) = 0
              IBUREPE (JBST,JBOT) = 0
              IBUREPR (JBST,JBOT) = 0
            ENDDO
          ENDDO

!*          3.2.1.2     INPUT BUFR GLOBAL ARRAY LENGTH

          IIBUFARL = IIGLBUFP

!*          3.2.1.3     INPUT BUFR GLOBAL ARRAY INITIAL POSITION

          IIGLBUFP = 0

!*          3.2.1.4     UNIQUE BUFR MESSAGE  NOS. FROM TO

          IBUMUQNF = MAX(1,
     &     MIN(ICBUFMNS,ITBUFMNS,IEBUFMNS,ISBUFMNS,
     &     IABUFMNS                            ))
          IBUMUQNT = MAX(ICBUFMNE,ITBUFMNE,IEBUFMNE,ISBUFMNE,
     &     IABUFMNE                            )

!*          3.2.2       DO IT

          CALL IRETBUFR(CLRUN,IBUFREP,ZBUFREP,IBUPROR,IBUREPR,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &     ITDLST,ITDEXP,
     &     ZVALUES,CLNAMES,CLUNITS,CLVALS,
     &     ZIGLOBUF,IIGLOBUF,IIBUFARL,IIGLBUFP,IIBUFMEL,
     &     INOIBUFM,IBUMUQNF,IBUMUQNT                   )

!*          3.2.3       PRINT SOME STATS. ON NO. OF PROCESSED REPORTS

          CALL BUFRSTA('TOOLS/RE',IBUPROR,IBUREPE,IBUREPR)
        ENDIF

!*          3.3         SPLIT COMPRESSED BUFR REPORTS AND POSSIBLY
!                       WRITE THEM OUT

        IF(LSPLITR)                        THEN

!*          3.3.1       INITIALISE OUTPUT AUX. BUFR FILE

          CALL INIOBUFF(CLRUN,'TEMP. BF',ISLOT)

!*          3.3.2       PRE SET


!*          3.3.2.1     BUFR ACCUMULATION ARRAYS
!                       1. IBUPROR = NO. OF PROCESSED REPORTS
!                       2. IBUREPE = NO. OF EXTRACTED REPORTS
!                       3. IBUREPR = NO. OF RETREIVED REPORTS

          DO JBOT = 1 , NMXBOT
            DO JBST = 1 , NMXBST
              IBUREPC (JBST,JBOT) = 0
              IBUREPS (JBST,JBOT) = 0
              IBUREPR (JBST,JBOT) = 0
            ENDDO
          ENDDO

!*          3.3.2.2     INPUT BUFR GLOBAL ARRAY LENGTH

          IIBUFARL = IIGLBUFP

!*          3.3.2.3     INPUT/OUTPUT BUFR GLOBAL ARRAY INITIAL POSITION

          IIGLBUFP = 0
          IOGLBUFP = 0

!*          3.3.2.4     NO. OF OUTPUT BUFR MASSAGES AND LEN OF OUTPUT
!                       GLOBAL BUFR ARRAY

          INOOBUFM = 0
          IOBUFARL = 0

!*          3.3.2.5     UNIQUE BUFR MESSAGE  NOS. FROM TO

          IBUMUQNF = MAX(1,
     &     MIN(ICBUFMNS,ITBUFMNS,IEBUFMNS,ISBUFMNS,
     &     IABUFMNS                            ))
          IBUMUQNT = MAX(ICBUFMNE,ITBUFMNE,IEBUFMNE,ISBUFMNE,
     &     IABUFMNE                            )

!*          3.3.3       SPLIT IT

          CALL ISPLITR(CLRUN,IBUFREP,ZBUFREP,IBUREPC,IBUREPS,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY, 
     &     ITDLST,ITDEXP,
     &     ZVALUES,CLNAMES,CLUNITS,CLVALS,
     &     ZIGLOBUF,IIGLOBUF,IIBUFARL,IIGLBUFP,IIBUFMEL,
     &     INOIBUFM,IBUMUQNF,IBUMUQNT,
     &     ZOGLOBUF,IOGLOBUF,IOBUFARL,IOGLBUFP,IOBUFMEL,
     &     INOOBUFM                                     )

!*          3.3.4       OUTPUT BUFR FILE

          CALL BUA2BUO(ZBUFREP ,IBUFREP ,
     &     ISLOT   ,
     &     ZOGLOBUF,IOGLOBUF,IOBUFARL,
     &     IOBUFMEL,INOOBUFM          )

!*          3.3.5       PRINT NO. OF PROCESSED REPORTS

          CALL BUFRSTA('TOOLS/DE',IBUREPC,IBUREPS,IBUREPR)

!*          3.3.6       FINISH OUTPUT AUX. FILE

          CALL FINOBUFF(CLRUN,'TEMP. BF',ISLOT)
        ENDIF  

!*          3.4         FINISH BUFR FILES PROCESSING

        IF(LOPRBUFR.OR.LSPLITR)            THEN
          ISLOT = 1

!*          3.4.1       CONVENTIONAL OBS. FILE

          IF(LCONVF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'CONV OBS',ISLOT)
          ENDIF

!*          3.4.2       TOVS FILE

          IF(LTOVSF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'TOVS OBS',ISLOT)
          ENDIF

!*          3.4.3       LEVEL-1C FILE

          IF(LATOVF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'LEVEL-1C OBS',ISLOT)
          ENDIF

!*          3.4.4       SCAT. FILE

          IF(LSCATF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'SCAT OBS',ISLOT)
          ENDIF

!*          3.4.5       SSMI/TRMM FILE

          IF(LSSMIF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'SSMI OBS',ISLOT)
          ENDIF

!*          3.4.6       GEOS FILE

          IF(LGEOSF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'GEOS OBS',ISLOT)
          ENDIF

!*          3.4.7       AUX. FILE

          IF(LAUXBF(ISLOT))               THEN
            CALL FINIBUFF(CLRUN,'AUX1 OBS',ISLOT)
          ENDIF

!*          3.4.8       DEBUG DECODER FILE

          CALL FINDEBDE(CLRUN)  

!*          3.4.9       DEBUG ENCODER FILE

          CALL FINDEBEN(CLRUN)  

!*          3.4.10      DEBUG DECODER FILE (FOR RANGE)

          CALL FINDEBRE(CLRUN)  
        ENDIF

!*          3.5         DEBUG BUFR DECODER

        IF(LBUGDE.OR.LBUGRE)              THEN   
          IF(LBUGDE)                        THEN
            CALL INIDEBDE(CLRUN,'READ')  
          ELSE
            CALL INIDEBDE(CLRUN,'WRITE')  
            CALL INIDEBRE(CLRUN,'READ')  
          ENDIF
          CALL DEBUGBDE(IBUFREP,ZBUFREP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &     ITDLST,ITDEXP,
     &     ZVALUES,CLNAMES,CLUNITS,CLVALS)
          IF(LBUGDE)                        THEN
            CALL FINDEBDE(CLRUN)  
          ELSE
            CALL FINDEBDE(CLRUN)  
            CALL FINDEBRE(CLRUN)  
          ENDIF
        ENDIF

!*          3.6         DEBUG BUFR ENCODER

        IF(LBUGEN)                        THEN   
          CALL INIDEBEN(CLRUN,'READ')  
          IF(.NOT.LBUGKY)                   THEN  
            CALL INIDEBDE(CLRUN,'WRITE')  
          ENDIF
          CALL DEBUGBEN(IBUFREP,ZBUFREP,
     &     ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &     ITDLST,ITDEXP,
     &     ZVALUES,CLNAMES,CLUNITS,CLVALS)
          CALL FINDEBEN(CLRUN)  
          IF(.NOT.LBUGKY)                   THEN  
            CALL FINDEBDE(CLRUN)  
          ENDIF
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             SIM. OBS. TOOLS
!                       ---------------

      IF(LSIMTOOL)     THEN

!*          4.0         TIME SLOT

        ISLOT   = 1

!*          4.1         SIM. OBS. FREE FROMAT CONVERSION FOR
!                       BUFRISATION

        IF(LSIMCONV)     THEN

!*          4.1.1       PRESET

          IIGLSIMP = 0
          INOISIMM = 0

          DO JCOT = 1 , NMXOTP
            DO JCCT = 1 , NMXOCT
              ISIPROR (JCCT,JCOT) = 0
              ISIREPE (JCCT,JCOT) = 0
            ENDDO
          ENDDO

!*          4.1.2       INITIALISE INPUT/OUTPUT SIM. OBS. FILES


!*          4.1.2.1     INPUT SIM. OBS. FILE

          ISLOTI = ISLOT
          CALL INIISIMF(CLRUN   ,
     &     ISLOT   ,
     &     ZSIMREP ,ISIMREP ,
     &     ZIGLOSIM,IIGLOSIM,IIGLSIMP,INOISIMM)

!*          4.1.2.2     OUTPUT SIM. OBS. FILE

          ISLOTO = ISLOTI + 1
          CALL INIOSIMF(CLRUN   ,ISLOTO)

!*          4.1.3       CONVERT IT

          IISIMARL = IIGLSIMP
          IIGLSIMP = 0
          ISIMUQNF = 1
          ISIMUQNT = INOISIMM
          CALL SIMCONV(CLRUN   ,
     &     ZSIMREP ,ISIMREP ,
     &     ZIGLOSIM,IIGLOSIM,IISIMARL,IIGLSIMP,
     &     INOISIMM,ISIMUQNF,ISIMUQNT,
     &     ISIPROR ,ISIREPE ,
     &     ZSIMREPO,ISIMREPO                   )

!*          4.1.4       STATISTICS

          CALL SIMSTA (CLRUN,ISIPROR,ISIREPE)

!*          4.1.5       FINISH OFF SIM. OBS FILES

          CALL FINISIMF(CLRUN,ISLOTI)
          CALL FINOSIMF(CLRUN,ISLOTO)
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             OTHER TOOLS
!                       -----------

!*
!-----------------------------------------------------------------------

!        6.             RETURN
!                       ------

      RETURN
      END SUBROUTINE TOOLS
