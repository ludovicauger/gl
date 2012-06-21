      SUBROUTINE BFDBASIN(CDRUN,KBUFREP ,PBUFREP ,
     &    KPLPAKET,KPLTYP   ,KPLSTP   ,
     &    KSUP    ,KSEC0    ,KSEC1    ,KSEC2    ,KSEC3    ,KSEC4   ,
     &    KKEY    ,KTDLST   ,KTDEXP   ,
     &    KPLSUP  ,KPLSEC0  ,KPLSEC1  ,KPLSEC2  ,KPLSEC3  ,KPLSEC4 ,
     &    KPLKEY  ,KPLTDLST ,KPLTDEXP ,KPLTDLEN ,KPLTDEXL ,
     &    PVALUES ,CDNAMES  ,CDUNITS  ,CDVALS   ,
     &    PPLVAL  ,CDPLNAM  ,CDPLUNI  ,CDPLVAL  ,
     &    PIGLOBUF,KIGLOBUF ,KIBUFMEL ,POGLOBUF ,KOGLOBUF ,KOBUFMEL,
     &    KBUPROR ,KBUREPE  ,KBUREPR  ,
     &    PICMDDR1,PICMDDR2 ,KICMDDR1 ,KICMDDR2 ,
     &    PIREPORT,PIHEADER ,PIBODYE  ,KIREPORT ,KIHEADER ,KIBODYE ,
     &    PIGLOCMA,KIGLOCMA ,
     &    KCMPROR ,KCMREPE  ,KCMREPR                                )

!**** SUBROUTINE BFDBASIN - SINGLE TASK (NON-MPP) BUFR FEEDBACK

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        MASTER ROUTINE FOR SINGLE TASK (NON-MPP) BUFR FEEDBACK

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
     &            NPVALS   ,NPCVALS  ,NPPLELM  ,NPPLPFM  ,LFDBBF
      USE PARCMA   , ONLY : JPMXICDL ,JPMXOTP  ,JPMXOCT
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXBEL   ,NMXHEL   ,NMXCRL   ,NMXDCL
      USE YOMGLP   , ONLY : NO6HTSL  ,NOCMA    ,NOBF
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMFDBAC , ONLY : LSINGFBF

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES(NPELEM )
     & ,CDPLNAM(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM )
     & ,CDPLUNI(NPPLELM,NPPLPFM,NOBF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (NPCVALS)
     & ,CDPLVAL(NPPLELM,NPPLPFM,NOBF)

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
     & PPLVAL  (NPVALS,NPPLPFM,NOBF)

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

     & ,KOGLOBUF(NMXGRBUL)  ,  KIGLOBUF(NMXGIBUL)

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
     & KPLSUP  (NPSUP ,NPPLPFM ,NOBF),KPLSEC0 (NPSEC0,NPPLPFM ,NOBF)
     & ,KPLSEC1 (NPSEC1,NPPLPFM ,NOBF),KPLSEC2 (NPSEC2,NPPLPFM ,NOBF)
     & ,KPLSEC3 (NPSEC3,NPPLPFM ,NOBF),KPLSEC4 (NPSEC4,NPPLPFM ,NOBF)
     & ,KPLKEY  (NPKEY ,NPPLPFM ,NOBF)

      INTEGER
     & KPLTDLEN (       NPPLPFM ,NOBF),KPLTDEXL (       NPPLPFM ,NOBF)
     & ,KPLTDLST (NPELEM,NPPLPFM ,NOBF),KPLTDEXP (NPELEM,NPPLPFM ,NOBF)

     & ,KPLPAKET (NPPLPFM ,NOBF),KPLTYP (NPPLPFM ,NOBF)
     & ,KPLSTP   (NPPLPFM ,NOBF)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             PRESET/INITIALISE
!                       -----------------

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

      ILENDDR = JPMXICDL
      INOICMAR= 0
      IIGLCMAP= 0
      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT
        CALL INICMAIO(CDRUN,ISLOT,
     &   PICMDDR1,KICMDDR1,PICMDDR2,KICMDDR2,ILENDDR,
     &   PIREPORT,KIREPORT,PIGLOCMA,KIGLOCMA,
     &   IIGLCMAP,INOICMAR)
      ENDDO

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

!*          3.1.7       NO. OF OUTPUT BUFR REPORTS MASSAGES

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
     &   KPLPAKET,KPLTYP   ,KPLSTP   ,
     &   KSUP    ,KSEC0    ,KSEC1    ,KSEC2    ,KSEC3    ,KSEC4   ,
     &   KKEY    ,KTDLST   ,KTDEXP   ,
     &   KPLSUP  ,KPLSEC0  ,KPLSEC1  ,KPLSEC2  ,KPLSEC3  ,KPLSEC4 ,
     &   KPLKEY  ,KPLTDLST ,KPLTDEXP ,KPLTDLEN ,KPLTDEXL ,
     &   PVALUES ,CDNAMES  ,CDUNITS  ,CDVALS   ,
     &   PPLVAL  ,CDPLNAM  ,CDPLUNI  ,CDPLVAL  ,
     &   PIGLOBUF,KIGLOBUF ,IIBUFARL ,IIGLBUFP ,KIBUFMEL,
     &   INOIBUFM,IBUMUQNF ,IBUMUQNT ,
     &   POGLOBUF,KOGLOBUF ,IOBUFARL ,IOGLBUFP ,KOBUFMEL,INOOBUFM,
     &   KBUPROR ,KBUREPE  ,KBUREPR  ,
     &   PIREPORT,KIREPORT ,
     &   PIGLOCMA,KIGLOCMA ,IICMAARL ,IIGLCMAP,
     &   INOICMAR,ICMMUQNF ,ICMMUQNT ,
     &   KCMPROR ,KCMREPE  ,KCMREPR                               )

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

      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT
        CALL FINCMAIO(CDRUN,ISLOT)
      ENDDO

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
      END SUBROUTINE BFDBASIN
