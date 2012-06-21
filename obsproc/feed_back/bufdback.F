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
!        BUPRQ    - INITIALISE BUFR PROCESSING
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
     &            NPKEY    ,NPELEM   ,NPVALS   ,NPCVALS  ,NPTSELM  ,
     &            NPTSPFM  ,NPSCELM  ,NPSCPFM  ,LBIGVALU ,LSPEEDUP ,
     &            LIBUFMER ,LOBUFMER
      USE PARCMA   , ONLY : JPMXGICL ,JPMXOTP  ,JPMXOCT
      USE YOMCMA   , ONLY : NMXGRCML ,NMXBEL   ,NMXHEL   ,NMXCRL   ,
     &            NMXDCL   ,LICMAMER
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI  ,NOBF
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE YOMIOD   , ONLY : NOUT
      USE YOMMPP   

#include "implic.h"
      CHARACTER*64
!    1 CLNAMES(JPELEM )
!    2,CLTSNAM(JPELEM,JPTSPFM)  , CLSCNAM(JPSCELM,JPSCPFM)
!--   Modified to be automatic arrays
     & CLNAMES(NPELEM )
     & ,CLTSNAM(NPTSELM,NPTSPFM,NOBF)  , CLSCNAM(NPSCELM,NPSCPFM,NOBF)
     & ,CLSMNAM(NPTSELM,NPTSPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*24
!    1 CLUNITS(JPELEM )
!    2,CLTSUNI(JTSLELM,JTSLPFM)  , CLSCUNI(JPSCELM,JPSCPFM) 
!--   Modified to be automatic arrays
     & CLUNITS(NPELEM )
     & ,CLTSUNI(NPTSELM,NPTSPFM,NOBF)  , CLSCUNI(NPSCELM,NPSCPFM,NOBF)
     & ,CLSMUNI(NPTSELM,NPTSPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*80
!    1 CLVALS (JPCVALS)
!    2,CLTSVAL(JPTSELM,JPTSPFM)  , CLSCVAL(JPSCELM,JPSCPFM)
!--   Modified to be automatic arrays
     & CLVALS (NPCVALS)
     & ,CLTSVAL(NPTSELM,NPTSPFM,NOBF)  , CLSCVAL(NPSCELM,NPSCPFM,NOBF)
     & ,CLSMVAL(NPTSELM,NPTSPFM,NOBF)

!-----------------------------------------------------------------------

      REAL
!    1 ZBUFREP (JPBFLI  )
!--   Modified to be automatic arrays
     & ZBUFREP (NPBFLI  )

!    1,ZVALUES (JPVALS  )
!--   Modified to be automatic arrays
     & ,ZVALUES (NPVALS  )

!    1,ZIREPORT(JPMXOCRL)  ,  ZIHEADER(JPMXOCHL)  ,  ZIBODYE(JPMXOCBL)
!    2,ZICMDDR1(JPMXOCDL)  ,  ZICMDDR2(JPMXOCDL)
!--   Modified to be automatic arrays
     & ,ZIREPORT(NMXCRL  )  ,  ZIHEADER(NMXHEL  )  ,  ZIBODYE(NMXBEL  )
     & ,ZICMDDR1(NMXDCL  )  ,  ZICMDDR2(NMXDCL  )

!    1,ZIGLOCMA(JPMXGRCL)
!--   Modified to be an automatic array with JPMXGRCL => NMXGRCML@yomcma.h
     & ,ZIGLOCMA(NMXGRCML)

     & ,ZOGLOBUF(JPMXGRBL)  ,  ZIGLOBUF(JPMXGRBL)

!-----------------------------------------------------------------------

      REAL
     & ZTSVAL  (NPVALS,NPTSPFM,NOBF)  ,  ZSCVAL  (NPVALS,NPSCPFM,NOBF)
     & ,ZSMVAL  (NPVALS,NPTSPFM,NOBF)

!-----------------------------------------------------------------------

      INTEGER
!    1 IBUFREP (JPBFLI  )
!--   Modified to be automatic arrays
     & IBUFREP (NPBFLI  )

!    1,ISUP    (JPSUP   )  ,  ISEC0   (JPSEC0  )  ,  ISEC1  (JPSEC1  )
!    2,ISEC2   (JPSEC2  )  ,  ISEC3   (JPSEC3  )  ,  ISEC4  (JPSEC4  )
!    3,IKEY    (JPKEY   )
!--   Modified to be automatic arrays
     & ,ISUP    (NPSUP   )  ,  ISEC0   (NPSEC0  )  ,  ISEC1  (NPSEC1  )
     & ,ISEC2   (NPSEC2  )  ,  ISEC3   (NPSEC3  )  ,  ISEC4  (NPSEC4  )
     & ,IKEY    (NPKEY   )

!    1,ITDLST  (JPELEM  )  ,  ITDEXP  (JPELEM  )
!--   Modified to be automatic arrays
     & ,ITDLST  (NPELEM  )  ,  ITDEXP  (NPELEM  )

!    1,IIREPORT(JPMXICRL)  ,  IIHEADER(JPMXICHL)  ,  IIBODYE(JPMXICBL)
!    2,IICMDDR1(JPMXICDL)  ,  IICMDDR2(JPMXICDL)
!--   Modified to be automatic arrays
     & ,IIREPORT(NMXCRL  )  ,  IIHEADER(NMXHEL  )  ,  IIBODYE(NMXBEL  )
     & ,IICMDDR1(NMXDCL  )  ,  IICMDDR2(NMXDCL  )

     & ,IIGLOCMA(JPMXGICL)

!    1,IOGLOBUF(JPMXGIBL)  ,  IIGLOBUF(JPMXGIBL)
!--   Modified to be an automatic array with JPMXGIBL => NMXGIBUL@combufr.h
     & ,IOGLOBUF(NMXGIBUL)  ,  IIGLOBUF(NMXGIBUL)

!    1,IIBUFMEL(JPMXBR  )  ,  IOBUFMEL(JPMXBR  )
!--   Modified to be an automatic array with JPMXBR => NMXBR@combufr.h
     & ,IIBUFMEL(NMXBR   )  ,  IOBUFMEL(NMXBR   )

     & ,IBUPROR (JPMXBST,JPMXBOT) , IBUREPE (JPMXBST,JPMXBOT)
     & ,IBUREPR (JPMXBST,JPMXBOT)

     & ,ICMPROR (JPMXOCT,JPMXOTP) , ICMREPE (JPMXOCT,JPMXOTP)
     & ,ICMREPR (JPMXOCT,JPMXOTP) , IDUMMY  (JPMXOCT,JPMXOTP)

!-----------------------------------------------------------------------

      INTEGER

!    1,ITSSUP (JPSUP ,JTSLPFM),ITSSEC0(JPSEC0,JTSLPFM)
!    2,ITSSEC1(JPSEC1,JTSLPFM),ITSSEC2(JPSEC2,JTSLPFM)
!    3,ITSSEC3(JPSEC3,JTSLPFM),ITSSEC4(JPSEC2,JTSLPFM)
!    4,ITSKEY (JPKEY ,JTSLPFM)
!    5,ISCSUP (JPSUP ,JPSCPFM),ISCSEC0(JPSEC0,JPSCPFM)
!    6,ISCSEC1(JPSEC1,JPSCPFM),ISCSEC2(JPSEC2,JPSCPFM)
!    7,ISCSEC3(JPSEC3,JPSCPFM),ISCSEC4(JPSEC2,JPSCPFM)
!    8,ISCKEY (JPKEY ,JPSCPFM)
!--   Modified to be automatic arrays
     & ITSSUP (NPSUP ,NPTSPFM,NOBF),ITSSEC0(NPSEC0,NPTSPFM,NOBF)
     & ,ITSSEC1(NPSEC1,NPTSPFM,NOBF),ITSSEC2(NPSEC2,NPTSPFM,NOBF)
     & ,ITSSEC3(NPSEC3,NPTSPFM,NOBF),ITSSEC4(NPSEC4,NPTSPFM,NOBF)
     & ,ITSKEY (NPKEY ,NPTSPFM,NOBF)
     & ,ISCSUP (NPSUP ,NPSCPFM,NOBF),ISCSEC0(NPSEC0,NPSCPFM,NOBF)
     & ,ISCSEC1(NPSEC1,NPSCPFM,NOBF),ISCSEC2(NPSEC2,NPSCPFM,NOBF)
     & ,ISCSEC3(NPSEC3,NPSCPFM,NOBF),ISCSEC4(NPSEC4,NPSCPFM,NOBF)
     & ,ISCKEY (NPKEY ,NPSCPFM,NOBF)
     & ,ISMSUP (NPSUP ,NPTSPFM,NOBF),ISMSEC0(NPSEC0,NPTSPFM,NOBF)
     & ,ISMSEC1(NPSEC1,NPTSPFM,NOBF),ISMSEC2(NPSEC2,NPTSPFM,NOBF)
     & ,ISMSEC3(NPSEC3,NPTSPFM,NOBF),ISMSEC4(NPSEC4,NPTSPFM,NOBF)
     & ,ISMKEY (NPKEY ,NPTSPFM,NOBF)

!    1,ITSTDLEN(       JPTSPFM)  ,  ITSTDEXL(       JPTSPFM)
!    2,ITSTDLST(JPELEM,JPTSPFM)  ,  ITSTDEXP(JPELEM,JPTSPFM)
!    3,ISCTDLEN(       JPSCPFM)  ,  ITSTDEXL(       JPSCPFM)
!    4,ITSTDLST(JPELEM,JPSCPFM)  ,  ITSTDEXP(JPELEM,JPSCPFM)
!--   Modified to be automatic arrays
     & ,ITSTDLEN(       NPTSPFM,NOBF)  ,  ITSTDEXL(       NPTSPFM,NOBF)
     & ,ITSTDLST(NPELEM,NPTSPFM,NOBF)  ,  ITSTDEXP(NPELEM,NPTSPFM,NOBF)
     & ,ISCTDLEN(       NPSCPFM,NOBF)  ,  ISCTDEXL(       NPSCPFM,NOBF)
     & ,ISCTDLST(NPELEM,NPSCPFM,NOBF)  ,  ISCTDEXP(NPELEM,NPSCPFM,NOBF)
     & ,ISMTDLEN(       NPTSPFM,NOBF)  ,  ISMTDEXL(       NPTSPFM,NOBF)
     & ,ISMTDLST(NPELEM,NPTSPFM,NOBF)  ,  ISMTDEXP(NPELEM,NPTSPFM,NOBF)

!    1,ITSPAKET(JPTSPFM),ITSTYP(JPTSPFM),ITSSTP(JPTSPFM)
!    2,ISCPAKET(JPSCPFM),ISCTYP(JPSCPFM),ISCSTP(JPSCPFM)
!--   Modified to be automatic arrays
     & ,ITSPAKET(NPTSPFM,NOBF),ITSTYP(NPTSPFM,NOBF),ITSSTP(NPTSPFM,NOBF)
     & ,ISCPAKET(NPSCPFM,NOBF),ISCTYP(NPSCPFM,NOBF),ISCSTP(NPSCPFM,NOBF)
     & ,ISMPAKET(NPTSPFM,NOBF),ISMTYP(NPTSPFM,NOBF),ISMSTP(NPTSPFM,NOBF)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZBUFREP (1),IBUFREP (1))
!    2,(ZIGLOBUF(1),IIGLOBUF(1)) , (ZOGLOBUF(1),IOGLOBUF(1))

!    1,(ZIREPORT(1),IIREPORT(1))
!    2,(ZIHEADER(1),IIHEADER(1))
!    3,(ZIBODYE (1),IIBODYE (1))
!    4,(ZICMDDR1(1),IICMDDR1(1))
!    5,(ZICMDDR2(1),IICMDDR2(1))
!    6,(ZIGLOCMA(1),IIGLOCMA(1))

!-----------------------------------------------------------------------

#ifdef PARAL
#endif
!-----------------------------------------------------------------------

#include "stmfun.h"
#ifdef PARAL
!*
!-----------------------------------------------------------------------

!        0.             Check LMPP-flag consistency
!                       ---------------------------

      if ( .not. LMPP .and. nproc .gt. 1 ) then
        WRITE(NOUT,'(''0SUBROUTINE BUFDBACK;'',
     &   '' LMPP-flag inconsistent with NPROC'')')
        WRITE(NOUT,*) 'LMPP=',LMPP,'  NPROC=',nproc
        call endrun
      endif
#endif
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
#ifdef PARAL

!*          1.4.1       Activate LIBUFMER/LOBUFMER options in MPP RUN

      CALL memory_usage(NOUT,'@BUFDBACK',0,0)
!--      if (LMPP) then
      if (LADJMER) then
        LIBUFMER = .true.      ! Since we have enough memory now; see PREPROC_MPP_BUFDBACK
        LICMAMER = .true.      ! Since we have enough memory now; see PREPROC_MPP_BUFDBACK
        LOBUFMER = .false.     ! Since we want to create them into the separate files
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

!*          1.13        DEFINE CMA RELATED PARAMETERS

      CALL SUCMA(LINCREM,LCANARI,NMDI)

!*          1.14        DEFINE SATELLITE ID's AND RETRIEVAL TYPES

      CALL SUSATID
      CALL SUSATRET

!*          1.15        INITIALISE BUFR SOFTWARE:
!                       1. BIG VALUES TO BE PACKED AS BUFR MISSING
!                          IND. MINUS 1
!                       2. SOFTWARE SPEEDUP BY REMEMBERING PREVIOUS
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
        WRITE(NOUT,'(''0BUFDBACK; MPP OPTION NOT IMPLEMENTED YET'')')
        CALL ENDRUN
#endif
        CALL BFDBAMPP(CLRUN,IBUFREP ,ZBUFREP ,
     &   ITSPAKET,ITSTYP  ,ITSSTP  ,ISCPAKET,ISCTYP  ,ISCSTP  ,
     &   ISMPAKET,ISMTYP  ,ISMSTP  ,
     &   ISUP    ,ISEC0   ,ISEC1   ,ISEC2   ,ISEC3   ,ISEC4   ,IKEY,
     &   ITDLST  ,ITDEXP  ,
     &   ITSSUP  ,ITSSEC0 ,ITSSEC1 ,ITSSEC2 ,ITSSEC3 ,ITSSEC4 ,ITSKEY,
     &   ITSTDLST,ITSTDEXP,ITSTDLEN,ITSTDEXL,
     &   ISMSUP  ,ISMSEC0 ,ISMSEC1 ,ISMSEC2 ,ISMSEC3 ,ISMSEC4 ,ISMKEY,
     &   ISMTDLST,ISMTDEXP,ISMTDLEN,ISMTDEXL,
     &   ISCSUP  ,ISCSEC0 ,ISCSEC1 ,ISCSEC2 ,ISCSEC3 ,ISCSEC4 ,ISCKEY,
     &   ISCTDLST,ISCTDEXP,ISCTDLEN,ISCTDEXL,
     &   ZVALUES ,CLNAMES ,CLUNITS ,CLVALS  ,
     &   ZTSVAL  ,CLTSNAM ,CLTSUNI ,CLTSVAL ,
     &   ZSMVAL  ,CLSMNAM ,CLSMUNI ,CLSMVAL ,
     &   ZSCVAL  ,CLSCNAM ,CLSCUNI ,CLSCVAL ,
     &   ZIGLOBUF,IIGLOBUF,IIBUFMEL,ZOGLOBUF,IOGLOBUF,IOBUFMEL,
     &   IBUPROR ,IBUREPE ,IBUREPR ,
     &   ZICMDDR1,ZICMDDR2,IICMDDR1,IICMDDR2,
     &   ZIREPORT,ZIHEADER,ZIBODYE ,IIREPORT,IIHEADER,IIBODYE ,
     &   ZIGLOCMA,IIGLOCMA,
     &   ICMPROR ,ICMREPE ,ICMREPR                                    )
      ELSE
        CALL BFDBASIN(CLRUN,IBUFREP ,ZBUFREP ,
     &   ITSPAKET,ITSTYP  ,ITSSTP  ,ISCPAKET,ISCTYP  ,ISCSTP  ,
     &   ISMPAKET,ISMTYP  ,ISMSTP  ,
     &   ISUP    ,ISEC0   ,ISEC1   ,ISEC2   ,ISEC3   ,ISEC4   ,IKEY,
     &   ITDLST  ,ITDEXP  ,
     &   ITSSUP  ,ITSSEC0 ,ITSSEC1 ,ITSSEC2 ,ITSSEC3 ,ITSSEC4 ,ITSKEY,
     &   ITSTDLST,ITSTDEXP,ITSTDLEN,ITSTDEXL,
     &   ISMSUP  ,ISMSEC0 ,ISMSEC1 ,ISMSEC2 ,ISMSEC3 ,ISMSEC4 ,ISMKEY,
     &   ISMTDLST,ISMTDEXP,ISMTDLEN,ISMTDEXL,
     &   ISCSUP  ,ISCSEC0 ,ISCSEC1 ,ISCSEC2 ,ISCSEC3 ,ISCSEC4 ,ISCKEY,
     &   ISCTDLST,ISCTDEXP,ISCTDLEN,ISCTDEXL,
     &   ZVALUES ,CLNAMES ,CLUNITS ,CLVALS  ,
     &   ZTSVAL  ,CLTSNAM ,CLTSUNI ,CLTSVAL ,
     &   ZSMVAL  ,CLSMNAM ,CLSMUNI ,CLSMVAL ,
     &   ZSCVAL  ,CLSCNAM ,CLSCUNI ,CLSCVAL ,
     &   ZIGLOBUF,IIGLOBUF,IIBUFMEL,ZOGLOBUF,IOGLOBUF,IOBUFMEL,
     &   IBUPROR ,IBUREPE ,IBUREPR ,
     &   ZICMDDR1,ZICMDDR2,IICMDDR1,IICMDDR2,
     &   ZIREPORT,ZIHEADER,ZIBODYE ,IIREPORT,IIHEADER,IIBODYE ,
     &   ZIGLOCMA,IIGLOCMA,
     &   ICMPROR ,ICMREPE ,ICMREPR                                    )
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

      RETURN
      END SUBROUTINE BUFDBACK
