      SUBROUTINE BFDBAMPP(CDRUN,KBUFREP ,PBUFREP ,
     &    KTSPAKET ,KTSTYP   ,KTSSTP   ,KATSPAKET,KATSTYP  ,KATSSTP ,
     &    KSCPAKET ,KSCTYP   ,KSCSTP   ,KSMPAKET ,KSMTYP   ,KSMSTP  ,
     &    KSUP     ,KSEC0    ,KSEC1    ,KSEC2    ,KSEC3    ,KSEC4   ,
     &    KKEY     ,KTDLST   ,KTDEXP   ,
     &    KTSSUP   ,KTSSEC0  ,KTSSEC1  ,KTSSEC2  ,KTSSEC3  ,KTSSEC4 ,
     &    KTSKEY   ,KTSTDLST ,KTSTDEXP ,KTSTDLEN ,KTSTDEXL ,
     &    KATSSUP  ,KATSSEC0 ,KATSSEC1 ,KATSSEC2 ,KATSSEC3 ,KATSSEC4,
     &    KATSKEY  ,KATSTDLST,KATSTDEXP,KATSTDLEN,KATSTDEXL,
     &    KSMSUP   ,KSMSEC0  ,KSMSEC1  ,KSMSEC2  ,KSMSEC3  ,KSMSEC4 ,
     &    KSMKEY   ,KSMTDLST ,KSMTDEXP ,KSMTDLEN ,KSMTDEXL ,
     &    KSCSUP   ,KSCSEC0  ,KSCSEC1  ,KSCSEC2  ,KSCSEC3  ,KSCSEC4 ,
     &    KSCKEY   ,KSCTDLST ,KSCTDEXP ,KSCTDLEN ,KSCTDEXL ,
     &    PVALUES  ,CDNAMES  ,CDUNITS  ,CDVALS   ,
     &    PTSVAL   ,CDTSNAM  ,CDTSUNI  ,CDTSVAL  ,
     &    PATSVAL  ,CDATSNAM ,CDATSUNI ,CDATSVAL ,
     &    PSMVAL   ,CDSMNAM  ,CDSMUNI  ,CDSMVAL  ,
     &    PSCVAL   ,CDSCNAM  ,CDSCUNI  ,CDSCVAL  ,
     &    PIGLOBUF ,KIGLOBUF ,KIBUFMEL ,POGLOBUF ,KOGLOBUF ,KOBUFMEL,
     &    KBUPROR  ,KBUREPE  ,KBUREPR  ,
     &    PICMDDR1 ,PICMDDR2 ,KICMDDR1 ,KICMDDR2 ,
     &    PIREPORT ,PIHEADER ,PIBODYE  ,KIREPORT ,KIHEADER ,KIBODYE ,
     &    PIGLOCMA ,KIGLOCMA ,
     &    KCMPROR  ,KCMREPE  ,KCMREPR                                )
!-----------------------------------------------------------------------

!**** SUBROUTINE BFDBAMPP - PARALLEL (MPP) BUFR FEEDBACK

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        MASTER ROUTINE FOR PARALLEL (MPP) BUFR FEEDBACK

!**   INTERFACE
!     ---------


!     METHOD
!     ------


!     EXTERNALS
!     ---------

!     INIIBUFF  - INITIALISE INPUT BUFR FILE
!     INICMAIO  - INITIALISE INPUT CMA FILE
!     INIOBUFF  - INITIALISE OUTPUT BUFR FILE
!     INIDEBDE  - INITIALISE BUFR DECODING DEBUG FILE
!     INIDEBEN  - INITIALISE BUFR ENCODING DEBUG FILE
!     INIDEBRE  - INITIALISE BUFR RANGE DEBUG FILE
!     SCANCMA   - SCAN CMA REPORTS
!     BUA2BUO   - AUX. BUFR TO OUTPUT BUFR
!     CMASTA    - CMA PROCESSING STAT.
!     BUFRSTA   - BUFR PROCESSING STAT.
!     FINIBUFF  - FINISH PROCESSING WITH INPUT BUFR FILE
!     FINCMAIO  - FINISH PROCESSING WITH INPUT CMA FILE
!     FINOBUFF  - FINISH PROCESSING WITH OUTPUT BUFR FILE
!     FINDEBDE  - FINISH PROCESSING WITH BUFR DECODING DEBUG FILE
!     FINDEBEN  - FINISH PROCESSING WITH BUFR ENCODING DEBUG FILE
!     FINDEBRE  - FINISH PROCESSING WITH BUFR RANGE DEBUG FILE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXGRBUL ,
     &            NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPCVALS  ,NPTSELM  ,NPTSPFM  ,NPATSELM ,
     &            NPATSPFM ,NPSMELM  ,NPSMPFM  ,NPSCELM  ,NPSCPFM  ,
     &            LFDBBF
      USE COMRUN   , ONLY : LMATCHUP ,LFREACMA ,LFWRICMA
      USE PARCMA   , ONLY : JPMXICDL ,JPMXOTP  ,JPMXOCT
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXBEL   ,NMXHEL   ,NMXCRL   ,NMXDCL
      USE YOMGLP   , ONLY : NO6HTSL  ,NOCMA    ,NOBF
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMFDBAC , ONLY : LSINGFBF
      USE YOMCIOD  , ONLY : CCMAIO   ,CACMAO
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"

      INTERFACE
#include "wtfunc_obsort.h"
#include "lib_obsort.h"
#include "getinfo_obsort.h"
      END INTERFACE

      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES(NPELEM )
     & ,CDTSNAM(NPTSELM,NPTSPFM,NOBF),CDATSNAM(NPATSELM,NPATSPFM,NOBF)
     & ,CDSCNAM(NPSCELM,NPSCPFM,NOBF),CDSMNAM (NPSMELM ,NPSMPFM ,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM )
     & ,CDTSUNI(NPTSELM,NPTSPFM,NOBF),CDATSUNI(NPATSELM,NPATSPFM,NOBF)
     & ,CDSCUNI(NPSCELM,NPSCPFM,NOBF),CDSMUNI (NPSMELM ,NPSMPFM ,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (NPCVALS)
     & ,CDTSVAL(NPTSELM,NPTSPFM,NOBF),CDATSVAL(NPATSELM,NPATSPFM,NOBF)
     & ,CDSCVAL(NPSCELM,NPSCPFM,NOBF),CDSMVAL (NPSMELM ,NPSMPFM ,NOBF)

!-----------------------------------------------------------------------

      REAL
     & PBUFREP (NPBFLI  )

     & ,PVALUES (NPVALS  )

     & ,PIREPORT(NMXCRL  )  ,  PIHEADER(NMXHEL  )  ,  PIBODYE(NMXBEL  )
     & ,PICMDDR1(NMXDCL  )  ,  PICMDDR2(NMXDCL  )

     & ,PIGLOCMA(NMXGRCML)

     & ,POGLOBUF(NMXGRBUL)  ,  PIGLOBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      REAL
     & PTSVAL  (NPVALS,NPTSPFM,NOBF)  ,  PATSVAL (NPVALS,NPATSPFM,NOBF)
     & ,PSCVAL  (NPVALS,NPSCPFM,NOBF)  ,  PSMVAL  (NPVALS,NPSMPFM ,NOBF)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFREP (NPBFLI  )

     & ,KSUP    (NPSUP   )  ,  KSEC0   (NPSEC0  )  ,  KSEC1  (NPSEC1  )
     & ,KSEC2   (NPSEC2  )  ,  KSEC3   (NPSEC3  )  ,  KSEC4  (NPSEC4  )
     & ,KKEY    (NPKEY   )

     & ,KTDLST  (NPELEM  )  ,  KTDEXP  (NPELEM  )

     & ,KIREPORT(NMXCRL  )  ,  KIHEADER(NMXHEL  )  ,  KIBODYE(NMXBEL  )
     & ,KICMDDR1(NMXDCL  )  ,  KICMDDR2(NMXDCL  )

     & ,KIGLOCMA(NMXGICML)

!--  1,KOGLOBUF(NMXGRBUL)  ,  KIGLOBUF(NMXGIBUL)
!*** A bug ??   ----^ (see declaration in SCANCMA for example)
     & ,KOGLOBUF(NMXGIBUL)  ,  KIGLOBUF(NMXGIBUL)

     & ,KIBUFMEL(NMXBR   )  ,  KOBUFMEL(NMXBR   )

     & ,KBUPROR (NMXBST ,NMXBOT )
     & ,KBUREPE (NMXBST ,NMXBOT )
     & ,KBUREPR (NMXBST ,NMXBOT )

     & ,KCMPROR (NMXOCT ,NMXOTP )
     & ,KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP )
     & ,IDUMMY  (JPMXOCT,JPMXOTP)

!-----------------------------------------------------------------------

      INTEGER
     & KTSSUP  (NPSUP ,NPTSPFM ,NOBF),KTSSEC0(NPSEC0,NPTSPFM ,NOBF)
     & ,KTSSEC1 (NPSEC1,NPTSPFM ,NOBF),KTSSEC2(NPSEC2,NPTSPFM ,NOBF)
     & ,KTSSEC3 (NPSEC3,NPTSPFM ,NOBF),KTSSEC4(NPSEC4,NPTSPFM ,NOBF)
     & ,KTSKEY  (NPKEY ,NPTSPFM ,NOBF)
     & ,KATSSUP (NPSUP ,NPATSPFM,NOBF),KATSSEC0(NPSEC0,NPATSPFM,NOBF)
     & ,KATSSEC1(NPSEC1,NPATSPFM,NOBF),KATSSEC2(NPSEC2,NPATSPFM,NOBF)
     & ,KATSSEC3(NPSEC3,NPATSPFM,NOBF),KATSSEC4(NPSEC4,NPATSPFM,NOBF)
     & ,KATSKEY (NPKEY ,NPATSPFM,NOBF)
     & ,KSCSUP  (NPSUP ,NPSCPFM ,NOBF),KSCSEC0(NPSEC0,NPSCPFM ,NOBF)
     & ,KSCSEC1 (NPSEC1,NPSCPFM ,NOBF),KSCSEC2(NPSEC2,NPSCPFM ,NOBF)
     & ,KSCSEC3 (NPSEC3,NPSCPFM ,NOBF),KSCSEC4(NPSEC4,NPSCPFM ,NOBF)
     & ,KSCKEY  (NPKEY ,NPSCPFM ,NOBF)
     & ,KSMSUP  (NPSUP ,NPSMPFM ,NOBF),KSMSEC0(NPSEC0,NPSMPFM ,NOBF)
     & ,KSMSEC1 (NPSEC1,NPSMPFM ,NOBF),KSMSEC2(NPSEC2,NPSMPFM ,NOBF)
     & ,KSMSEC3 (NPSEC3,NPSMPFM ,NOBF),KSMSEC4(NPSEC4,NPSMPFM ,NOBF)
     & ,KSMKEY  (NPKEY ,NPSMPFM ,NOBF)

      INTEGER
     & KTSTDLEN (       NPTSPFM ,NOBF),KTSTDEXL (       NPTSPFM ,NOBF)
     & ,KTSTDLST (NPELEM,NPTSPFM ,NOBF),KTSTDEXP (NPELEM,NPTSPFM ,NOBF)
     & ,KATSTDLEN(       NPATSPFM,NOBF),KATSTDEXL(       NPATSPFM,NOBF)
     & ,KATSTDLST(NPELEM,NPATSPFM,NOBF),KATSTDEXP(NPELEM,NPATSPFM,NOBF)
     & ,KSCTDLEN (       NPSCPFM ,NOBF),KSCTDEXL (       NPSCPFM ,NOBF)
     & ,KSCTDLST (NPELEM,NPSCPFM ,NOBF),KSCTDEXP (NPELEM,NPSCPFM ,NOBF)
     & ,KSMTDLEN (       NPSMPFM ,NOBF),KSMTDEXL (       NPSMPFM ,NOBF)
     & ,KSMTDLST (NPELEM,NPSMPFM ,NOBF),KSMTDEXP (NPELEM,NPSMPFM ,NOBF)

     & ,KTSPAKET (NPTSPFM ,NOBF),KTSTYP (NPTSPFM ,NOBF)
     & ,KTSSTP   (NPTSPFM ,NOBF)
     & ,KATSPAKET(NPATSPFM,NOBF),KATSTYP(NPATSPFM,NOBF)
     & ,KATSSTP  (NPATSPFM,NOBF)
     & ,KSCPAKET (NPSCPFM ,NOBF),KSCTYP (NPSCPFM ,NOBF)
     & ,KSCSTP   (NPSCPFM ,NOBF)
     & ,KSMPAKET (NPSMPFM ,NOBF),KSMTYP (NPSMPFM ,NOBF)
     & ,KSMSTP   (NPSMPFM ,NOBF)

!-----------------------------------------------------------------------

      integer info(8)
      character*14 CL_cmafile_in(2), CL_cmafile_out
      real zddrs(2 * NMXDCL)

!-----------------------------------------------------------------------

#include "stmfun.h"

!*
!-----------------------------------------------------------------------

!        1.             PRESET/INITIALISE
!                       -----------------

      if (LMATCHUP) then

!        1.1            Run the MATCHUP via the OBSORT library interface
!                       CCMA data is read from a file (CMA AUX).
!                       ECMA data is read from a file (principal CMA).
!                       Upon return the updated ECMA-data resides
!                       in the array PIGLOCMA and DDRs are stored as well.
!                       Thus we don't have to read the ECMA anymore
!                       since it's already in memory.

!--   Everybody operates with its own chunk of ECMA-data, but
!     with distributed CCMA-data
        i_collect_node = -1

!--   Input files: Index no. 1=CCMA, no. 2=ECMA
        CL_cmafile_in(1) = CACMAO(1) ! CCMA
        CL_cmafile_in(2) = CCMAIO(1) ! ECMA

!--   Call the actual OBSORT library interface. 
!     Here, in the MATCHUP, it'll pick up the updated CCMA-reports and 
!     re-shuffle them and finally update the (local) ECMA-file.

!===  The following is NOT true anymore: We do write this file, 
!     if LFWRICMA is TRUE:
!     "However, here the update never goes into the physical file
!     since we have organized things so that the ECMA gets updated
!     while in memory."

        if (LFWRICMA) then

!--   Output file (updated ECMA):
          CL_cmafile_out = '_'//CCMAIO(1) ! Updated ECMA

          WRITE(NOUT,'(1x,a)') 
     &     'BFDBAMPP: The updated ECMA will be written to a file="'//
     &     trim(adjustl(CL_cmafile_out))//'"'

          CALL lib_obsort(
     &     'MATCHUP',
     &     NOUT, i_collect_node,
     &     info, size(info),
     &     iret,
!--   Optional part:
     &     cmafile_out=CL_cmafile_out, ! Updated ECMA-file
     &     cmafile_in=CL_cmafile_in(1:2),
     &     cma_out=PIGLOCMA, ! Updated ECMA goes here
     &     ddr_out=zddrs)    ! ... and its all DDRs go here

!--   Despite the PIGLOCMA contains the updated ECMA,
!     the ECMA will be read by the PROGRAM from the updated ECMA-file.
          if (LFREACMA) then
            CCMAIO(1) = CL_cmafile_out
            NOCMA     = 1
            WRITE(NOUT,'(1x,a)') 
     &      'BFDBAMPP: The updated ECMA will be read from a file="'//
     &      trim(adjustl(CCMAIO(1)))//'"'
          endif

        else

          WRITE(NOUT,'(1x,a)') 
     &     'BFDBAMPP: The updated ECMA will NOT be written to a file'

          CALL lib_obsort(
     &     'MATCHUP',
     &     NOUT, i_collect_node,
     &     info, size(info),
     &     iret,
!--   Optional part:
     &     cmafile_in=CL_cmafile_in(1:2),
     &     cma_out=PIGLOCMA, ! Updated ECMA goes here
     &     ddr_out=zddrs)    ! ... and its all DDRs go here

          LFREACMA = .FALSE.     ! We can't read what we haven't written

        endif

!---------------------- MATCHUP is skipped ----------------------

      else
        WRITE(NOUT,'(//,1x,a,//)') 'BFDBAMPP: MATCHUP is skipped'
      endif

!*
!-----------------------------------------------------------------------

!        2.             INITIALISE INPUT/OUTPUT OBS. FILES PROCESSING
!                       ---------------------------------------------


!*          2.1         PRESET

      IIGLBUFP = 0
      INOIBUFM = 0

      IBUFMESO = 0
      IBUFMEEO = 0

      IABUFMNS = 0
      IABUFMNE = 0

!*          2.2         INPUT AUX. FEEDBACK BUFR FILE

      IF(LFDBBF)           THEN
!        DO 2201 JSLOT = 1 , NOBF
        DO JSLOT = 1 , NOCMA
          ISLOT = JSLOT
          IABUFMNS = IABUFMNS + IBUFMESO
          IABUFMNE = IABUFMNE + IBUFMEEO
          CALL INIIBUFF(CDRUN,'F.B. OBS',
     &     ISLOT,
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,IABUFMNS,IABUFMNE)
          IBUFMESO = IABUFMNE
          IBUFMEEO = IABUFMNE 
        ENDDO
      ENDIF

!*          2.3         INPUT CMA FILE

      if (LMATCHUP .and. .not. LFREACMA) then

!--   In the MPP-version, where the MATCHUP has been performed
!     the ECMA-array (PIGLOCMA) as well as DDRs already exist in memory

        INOICMAR = NMXBR
        IIGLCMAP = size(PIGLOCMA)

        i_offset = NMXDCL
        do j=1,NMXDCL
          PICMDDR1(j) = zddrs(           j)
          PICMDDR2(j) = zddrs(i_offset + j)
        enddo

        CALL CONRCD2I('DDR 1',PICMDDR1,KICMDDR1)
        CALL CONRCD2C('DDR 1',PICMDDR1,KICMDDR1)
        CALL CONRCD2I('DDR 2',PICMDDR2,KICMDDR2)
        CALL CONRCD2C('DDR 2',PICMDDR2,KICMDDR2)

      endif

      if (.not. LMATCHUP .or. LFREACMA) then
        ILENDDR = JPMXICDL
        INOICMAR= 0
        IIGLCMAP= 0
        DO JSLOT = 1 , NOCMA
          ISLOT = JSLOT
          CALL INICMAIO(CDRUN,ISLOT,
     &     PICMDDR1,KICMDDR1,PICMDDR2,KICMDDR2,ILENDDR,
     &     PIREPORT,KIREPORT,PIGLOCMA,KIGLOCMA,
     &     IIGLCMAP,INOICMAR)
        ENDDO
      endif


!*          2.4         OUTPUT FILES


!*          2.4.1       TEMPORARY FEEDBACK BUFR FILES

      DO JSLOT = 1 , NOBF
        ISLOT = JSLOT
        IF(LSINGFBF)             THEN
          CALL INIOBUFF(CDRUN,'TEMP. BF',ISLOT)
        ELSE
          CALL INIOBUFF(CDRUN,'CONV OBS',ISLOT)
          CALL INIOBUFF(CDRUN,'TOVS OBS',ISLOT)
          CALL INIOBUFF(CDRUN,'ATOV OBS',ISLOT)
          CALL INIOBUFF(CDRUN,'AUX1 OBS',ISLOT)  
          CALL INIOBUFF(CDRUN,'AUX2 OBS',ISLOT)  
          CALL INIOBUFF(CDRUN,'SCAT OBS',ISLOT)
          CALL INIOBUFF(CDRUN,'SSMI OBS',ISLOT)
          CALL INIOBUFF(CDRUN,'GEOS OBS',ISLOT)
        ENDIF  
      ENDDO

!*          2.5         BUFR DEBUG FILES


!*          2.5.1       BUFR DECODER DEBUG FILE

      CALL INIDEBDE(CDRUN,'WRITE')

!*          2.5.2       BUFR ENCODER DEBUG FILE

      CALL INIDEBEN(CDRUN,'WRITE')

!*          2.5.3       BUFR DECODER DEBUG FILE (FOR RANGE)

      CALL INIDEBRE(CDRUN,'WRITE')
!*
!-----------------------------------------------------------------------

!        3.             BUFR FEEDBACK CREATION
!                       ----------------------


!*          3.1         PRESET CMA SCAN


!*          3.1.1       PRE SET BUFR ACCUMULATION ARRAYS
!                       1. KBUPROR = NO. OF PROCESSED REPORTS  
!                       2. KBUREPE = NO. OF EXTRACTED REPORTS  
!                       3. KBUREPR = NO. OF RETRIEVED REPORTS  

      DO JBOT = 1 , NMXBOT
        DO JBST = 1 , NMXBST
          KBUPROR (JBST,JBOT) = 0
          KBUREPE (JBST,JBOT) = 0
          KBUREPR (JBST,JBOT) = 0
        ENDDO
      ENDDO

!*          3.1.2       PRE SET CMA ACCUMULATION ARRAYS
!                       1. KCMPROR = NO. OF PROCESSED REPORTS  
!                       2. KCMREPE = NO. OF EXTRACTED REPORTS  
!                       3. KCMREPR = NO. OF RETRIEVED REPORTS  

      DO JCOT = 1 , NMXOTP
        DO JCCT = 1 , NMXOCT
          KCMPROR (JCCT,JCOT) = 0
          KCMREPE (JCCT,JCOT) = 0
          KCMREPR (JCCT,JCOT) = 0
          IDUMMY  (JCCT,JCOT) = 0
        ENDDO
      ENDDO

!*          3.1.4       INPUT BUFR/CMA GLOBAL ARRAY LENGTHS

      IIBUFARL = IIGLBUFP
      IICMAARL = IIGLCMAP

!*          3.1.5       INPUT BUFR/CMA GLOBAL ARRAYS INITIAL POSITIONS

      IIGLBUFP = 0
      IIGLCMAP = 0

!*          3.1.6       OUTPUT BUFR GLOBAL ARRAY INITIAL POSITION

      IOGLBUFP = 0

!*          3.1.7       NO. OF OUTPUT BUFR REPORTS MESSAGES

      INOOBUFM = 0

!*          3.1.8       OUTPUT BUFR GLOBAL ARRAY LENGTH

      IOBUFARL = 0

!*          3.1.9       UNIQUE BUFR MESSAGES NOS. FROM TO

      IBUMUQNF = IABUFMNS
      IBUMUQNT = IABUFMNE

!*          3.1.10      UNIQUE CMA REPORTS  NOS. FROM TO

      ICMMUQNF = 1
      ICMMUQNT = INOICMAR

!*          3.2         SCAN CMA REPORTS

      CALL SCANCMA (CDRUN   ,KBUFREP ,PBUFREP ,
     &   KTSPAKET,KTSTYP  ,KTSSTP  ,KATSPAKET,KATSTYP,KATSSTP ,
     &   KSCPAKET,KSCTYP  ,KSCSTP  ,KSMPAKET ,KSMTYP ,KSMSTP  ,
     &   KSUP    ,KSEC0   ,KSEC1   ,KSEC2    ,KSEC3  ,KSEC4   ,
     &   KKEY    ,KTDLST  ,KTDEXP  ,
     &   KTSSUP  ,KTSSEC0 ,KTSSEC1 ,KTSSEC2 ,KTSSEC3 ,KTSSEC4 ,
     &   KTSKEY  ,KTSTDLST,KTSTDEXP,KTSTDLEN,KTSTDEXL,
     &   KATSSUP ,KATSSEC0,KATSSEC1,KATSSEC2,KATSSEC3,KATSSEC4,
     &   KATSKEY ,KTSTDLST,KTSTDEXP,KTSTDLEN,KTSTDEXL,
     &   KSMSUP  ,KSMSEC0 ,KSMSEC1 ,KSMSEC2 ,KSMSEC3 ,KSMSEC4 ,
     &   KSMKEY  ,KSMTDLST,KSMTDEXP,KSMTDLEN,KSMTDEXL,
     &   KSCSUP  ,KSCSEC0 ,KSCSEC1 ,KSCSEC2 ,KSCSEC3 ,KSCSEC4 ,
     &   KSCKEY  ,KSCTDLST,KSCTDEXP,KSCTDLEN,KSCTDEXL,
     &   PVALUES ,CDNAMES ,CDUNITS ,CDVALS  ,
     &   PTSVAL  ,CDTSNAM ,CDTSUNI ,CDTSVAL ,
     &   PATSVAL ,CDATSNAM,CDATSUNI,CDATSVAL ,
     &   PSMVAL  ,CDSMNAM ,CDSMUNI ,CDSMVAL ,
     &   PSCVAL  ,CDSCNAM ,CDSCUNI ,CDSCVAL ,
     &   PIGLOBUF,KIGLOBUF,IIBUFARL,IIGLBUFP,KIBUFMEL,
     &   INOIBUFM,IBUMUQNF,IBUMUQNT,
     &   POGLOBUF,KOGLOBUF,IOBUFARL,IOGLBUFP,KOBUFMEL,INOOBUFM,
     &   KBUPROR ,KBUREPE ,KBUREPR ,
     &   PIREPORT,KIREPORT,
     &   PIGLOCMA,KIGLOCMA,IICMAARL,IIGLCMAP,
     &   INOICMAR,ICMMUQNF,ICMMUQNT,
     &   KCMPROR ,KCMREPE ,KCMREPR                             )

!*          3.4         OUTPUT FILES


!*          3.4.1       BUFR

      DO JSLOT = 1 , NO6HTSL
        ISLOT = JSLOT
        CALL BUA2BUO(PBUFREP ,KBUFREP ,
     &   ISLOT   ,
     &   POGLOBUF,KOGLOBUF,IOBUFARL,
     &   KOBUFMEL,INOOBUFM          )
      ENDDO

!*          3.5         PRINT STATISTICS ETC.


!*          3.5.1       NO. OF CMA  PROCESSED/EXTRACTED/RETRIEVED REP.

      CALL CMASTA (CDRUN,KCMPROR,KCMREPE,KCMREPR,IDUMMY )

!*          3.5.2       NO. OF BUFR PROCESSED/EXTRACTED/RETRIEVED REP.

      CALL BUFRSTA(CDRUN,KBUPROR,KBUREPE,KBUREPR)
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF INPUT/OUTPUT FILES PROCESSING
!                       ----------------------------------------


!*          4.1         INPUT FILES


!*          4.1.1       FEEDBACK BUFR FILE

      IF(LFDBBF)          THEN
!        DO 4111 JSLOT = 1 , NOBF
        DO JSLOT = 1 , NOCMA
          ISLOT = JSLOT
          CALL FINIBUFF(CDRUN,'F.B. OBS',ISLOT)
        ENDDO
      ENDIF

!*          4.1.2       CMA FILE

      if (LMATCHUP .and. .not. LFREACMA) then

!--   In the MPP-run the CMA-file was not even opened due to the
!     transparent input of the ECMA during the MATCHUP-phase.

         continue

      endif

      if (.not. LMATCHUP .or. LFREACMA) then

        DO JSLOT = 1 , NOCMA
          ISLOT = JSLOT
          CALL FINCMAIO(CDRUN,ISLOT)
        ENDDO

      endif


!*          4.2         OUTPUT FILE


!*          4.2.1       TEMPORARY FEEDBACK OUTPUT BUFR FILE

      DO JSLOT = 1 , NOBF
        ISLOT = JSLOT
        IF(LSINGFBF)             THEN
          CALL FINOBUFF(CDRUN,'TEMP. BF',ISLOT)
        ELSE
          CALL FINOBUFF(CDRUN,'CONV OBS',ISLOT)
          CALL FINOBUFF(CDRUN,'TOVS OBS',ISLOT)
          CALL FINOBUFF(CDRUN,'ATOV OBS',ISLOT)
          CALL FINOBUFF(CDRUN,'AUX1 OBS',ISLOT)  
          CALL FINOBUFF(CDRUN,'AUX2 OBS',ISLOT)  
          CALL FINOBUFF(CDRUN,'SCAT OBS',ISLOT)
          CALL FINOBUFF(CDRUN,'SSMI OBS',ISLOT)
          CALL FINOBUFF(CDRUN,'GEOS OBS',ISLOT)
        ENDIF
      ENDDO

!*          4.3         BUFR DEBUG FILES


!*          4.3.1       BUFR DECODER DEBUG FILE

      CALL FINDEBDE(CDRUN)

!*          4.3.2       BUFR ENCODER DEBUG FILE

      CALL FINDEBEN(CDRUN)

!*          4.3.3       BUFR DECODER DEBUG FILE

      CALL FINDEBRE(CDRUN)
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE BFDBAMPP
