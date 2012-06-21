      SUBROUTINE BUFDBACK

!**** SUBROUTINE BUFDBACK - START-UP OF BUFR FEEDBACK

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        START-UP FOR BUFR FEEDBACK

!**   INTERFACE
!     ---------

!        CALL BUFDBACK

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        SUIOD    - INITIALISE I/O
!        SUNUMC   - SET NUMERICAL CONSTANTS
!        SETCOM   - SET COMMON VARIABLES
!        DEFRUN   - DEFINE RUN
!        SULIM    - SET LIMITS
!        SUVNMB   - SET VARIABLES' NUMBERS
!        SULEVLAY - SET LEVEL/LAYER STRUCTURES
!        SUCMOCTP - SET CMA OBS./CODE TYPES
!        SUBUOCTP - SET BUFR OBS./CODE TYPES
!        SUEVENTS - SET EVENTS
!        SUFLTXT  - SET FLAGS
!        SUCODES  - SET CODES
!        SETBUFR  - SET BUFR FORMAT
!        SUCMA    - SET CMA FORMAT
!        SUSATID  - SET SATELLITE ID's
!        SUSATRET - SET SATELLITE RETRIEVALS
!        BUSET    - INITIALISE BUFR PROCESSING
!        PREAMB   - PRINT SETUP
!        ENDRUN   - ABORT
!        BFDBASIN - START BUFR FEEDBACK (SINGLE TASK)

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP     ,LADJMER
      USE PARBUFR  , ONLY : JPMXGRBL ,JPMXBOT  ,JPMXBST
      USE COMBUFR  , ONLY : NMXGIBUL ,NMXBR    ,NPBFLI   ,NPSUP    ,
     &            NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,
     &            NPKEY    ,NPELEM   ,NPVALS   ,NPCVALS  ,
     &            NPPLELM  ,NPPLPFM  ,
     &            LBIGVALU ,LSPEEDUP ,LIBUFMER ,LOBUFMER ,LBIGVALUE
      USE PARCMA   , ONLY : JPMXGICL ,JPMXOTP  ,JPMXOCT
      USE YOMCMA   , ONLY : NMXGRCML ,NMXBEL   ,NMXHEL   ,NMXCRL   ,
     &            NMXDCL   ,LICMAMER
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI  ,NOBF
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*64
     & CLNAMES(NPELEM )
     & ,CLPLNAM(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*24
     & CLUNITS(NPELEM )
     & ,CLPLUNI(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*80
     & CLVALS (NPCVALS)
     & ,CLPLVAL(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      REAL
     & ZBUFREP (NPBFLI  )

     & ,ZVALUES (NPVALS  )

     & ,ZIREPORT(NMXCRL  )  ,  ZIHEADER(NMXHEL  )  ,  ZIBODYE(NMXBEL  )
     & ,ZICMDDR1(NMXDCL  )  ,  ZICMDDR2(NMXDCL  )

     & ,ZIGLOCMA(NMXGRCML)

     & ,ZOGLOBUF(JPMXGRBL)  ,  ZIGLOBUF(JPMXGRBL)

!-----------------------------------------------------------------------

      REAL
     & ZPLVAL  (NPVALS,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      INTEGER
     & IBUFREP (NPBFLI  )

     & ,ISUP    (NPSUP   )  ,  ISEC0   (NPSEC0  )  ,  ISEC1  (NPSEC1  )
     & ,ISEC2   (NPSEC2  )  ,  ISEC3   (NPSEC3  )  ,  ISEC4  (NPSEC4  )
     & ,IKEY    (NPKEY   )

     & ,ITDLST  (NPELEM  )  ,  ITDEXP  (NPELEM  )

     & ,IIREPORT(NMXCRL  )  ,  IIHEADER(NMXHEL  )  ,  IIBODYE(NMXBEL  )
     & ,IICMDDR1(NMXDCL  )  ,  IICMDDR2(NMXDCL  )

     & ,IIGLOCMA(JPMXGICL)

     & ,IOGLOBUF(NMXGIBUL)  ,  IIGLOBUF(NMXGIBUL)

     & ,IIBUFMEL(NMXBR   )  ,  IOBUFMEL(NMXBR   )

     & ,IBUPROR (JPMXBST,JPMXBOT) , IBUREPE (JPMXBST,JPMXBOT)
     & ,IBUREPR (JPMXBST,JPMXBOT)

     & ,ICMPROR (JPMXOCT,JPMXOTP) , ICMREPE (JPMXOCT,JPMXOTP)
     & ,ICMREPR (JPMXOCT,JPMXOTP) , IDUMMY  (JPMXOCT,JPMXOTP)

!-----------------------------------------------------------------------

      INTEGER

     & IPLSUP  (NPSUP ,NPPLPFM ,NOBF),IPLSEC0 (NPSEC0,NPPLPFM ,NOBF)
     & ,IPLSEC1 (NPSEC1,NPPLPFM ,NOBF),IPLSEC2 (NPSEC2,NPPLPFM ,NOBF)
     & ,IPLSEC3 (NPSEC3,NPPLPFM ,NOBF),IPLSEC4 (NPSEC4,NPPLPFM ,NOBF)
     & ,IPLKEY  (NPKEY ,NPPLPFM ,NOBF)


      INTEGER
     & IPLTDLEN (       NPPLPFM ,NOBF),IPLTDEXL (       NPPLPFM ,NOBF)
     & ,IPLTDLST (NPELEM,NPPLPFM ,NOBF),IPLTDEXP (NPELEM,NPPLPFM ,NOBF)

     & ,IPLPAKET (NPPLPFM ,NOBF),IPLTYP (NPPLPFM ,NOBF)
     & ,IPLSTP   (NPPLPFM ,NOBF)

!-----------------------------------------------------------------------


#include "stmfun.h"

!*
!-----------------------------------------------------------------------

!        1.             INITIALISE COMMON VARIABLES
!                       ---------------------------

      CLRUN = 'BUFDBACK'

!*          1.1         DEFINE I/O DEVICE NUMBERS

!      CALL SUIOD  (CLRUN)

!*          1.2         DEFINE NUMERICAL CONSTANTS

!     LLRNAML = .TRUE.
!     CALL SUNUMC(NOUT,LLRNAML)

!*          1.3         PRESET COMMON VARIABLES

!     CALL SETCOM (CLRUN)

!*          1.4         DEFINE RUN

!     CALL DEFRUN (CLRUN)


!*          1.4.1       Activate LIBUFMER/LOBUFMER options in MPP RUN

      if (LMPP) then
         CALL memory_usage(NOUT,'@BUFDBACK',0,0) ! OBSORT-routine
         if (LADJMER) then
            LIBUFMER = .true.   ! Since we have enough memory now; see PREPROC_MPP_BUFDBACK
            LICMAMER = .true.   ! Since we have enough memory now; see PREPROC_MPP_BUFDBACK
            LOBUFMER = .false.  ! Since we want to create them into the separate files
         endif
      endif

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

!*          1.14        DEFINE SATELLITE ID's AND RETRIEVAL TYPES

      CALL SUSATID
      CALL SUSATRET

!*          1.15        INITIALISE BUFR SOFTWARE:
!                     1-2. BIG VALUES TO BE PACKED AS BUFR MISSING
!                          IND. MINUS 1
!                       3. SOFTWARE SPEEDUP BY REMEMBERING PREVIOUS
!                          REPORT
!                       4. NEW KEY OPTION (NOT USED BY US; SET TO 0)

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
!     CALL BUPRQ(IBIGVALU,ISPEEDUP,INEWKEY)
      CALL BUSET(IBIGVALU,ISPEEDUP,INEWKEY,IBIGVALUE,
     &           IDUMMY1 ,IDUMMY2 ,IDUMMY3,IDUMMY4   )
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
        CALL BFDBAMPP(CLRUN,IBUFREP ,ZBUFREP ,
     &   IPLPAKET,IPLTYP   ,IPLSTP   ,
     &   ISUP    ,ISEC0    ,ISEC1    ,ISEC2    ,ISEC3    ,ISEC4   ,
     &   IKEY    ,ITDLST   ,ITDEXP   ,
     &   IPLSUP  ,IPLSEC0  ,IPLSEC1  ,IPLSEC2  ,IPLSEC3  ,IPLSEC4 ,
     &   IPLKEY  ,IPLTDLST ,IPLTDEXP ,IPLTDLEN ,IPLTDEXL ,
     &   ZVALUES ,CLNAMES  ,CLUNITS  ,CLVALS   ,
     &   ZPLVAL  ,CLPLNAM  ,CLPLUNI  ,CLPLVAL  ,
     &   ZIGLOBUF,IIGLOBUF ,IIBUFMEL ,ZOGLOBUF ,IOGLOBUF ,IOBUFMEL,
     &   IBUPROR ,IBUREPE  ,IBUREPR  ,
     &   ZICMDDR1,ZICMDDR2 ,IICMDDR1 ,IICMDDR2 ,
     &   ZIREPORT,ZIHEADER ,ZIBODYE  ,IIREPORT ,IIHEADER ,IIBODYE ,
     &   ZIGLOCMA,IIGLOCMA ,
     &   ICMPROR ,ICMREPE  ,ICMREPR                                )
      ELSE
        CALL BFDBASIN(CLRUN,IBUFREP ,ZBUFREP,
     &   IPLPAKET,IPLTYP   ,IPLSTP   ,
     &   ISUP    ,ISEC0    ,ISEC1    ,ISEC2    ,ISEC3    ,ISEC4   ,
     &   IKEY    ,ITDLST   ,ITDEXP   ,
     &   IPLSUP  ,IPLSEC0  ,IPLSEC1  ,IPLSEC2  ,IPLSEC3  ,IPLSEC4 ,
     &   IPLKEY  ,IPLTDLST ,IPLTDEXP ,IPLTDLEN ,IPLTDEXL ,
     &   ZVALUES ,CLNAMES  ,CLUNITS  ,CLVALS   ,
     &   ZPLVAL  ,CLPLNAM  ,CLPLUNI  ,CLPLVAL  ,
     &   ZIGLOBUF,IIGLOBUF ,IIBUFMEL ,ZOGLOBUF ,IOGLOBUF ,IOBUFMEL,
     &   IBUPROR ,IBUREPE  ,IBUREPR  ,
     &   ZICMDDR1,ZICMDDR2 ,IICMDDR1 ,IICMDDR2 ,
     &   ZIREPORT,ZIHEADER ,ZIBODYE  ,IIREPORT ,IIHEADER ,IIBODYE ,
     &   ZIGLOCMA,IIGLOCMA ,
     &   ICMPROR ,ICMREPE  ,ICMREPR                                )
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

      RETURN
      END SUBROUTINE BUFDBACK
