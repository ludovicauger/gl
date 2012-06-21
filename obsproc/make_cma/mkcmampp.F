      SUBROUTINE MKCMAMPP(CDRUN,
     &                    KBUFREP ,PBUFREP ,KBUFSPL ,PBUFSPL ,
     &                    KSUP    ,KSEC0   ,KSEC1   ,KSEC2   ,KSEC3 ,
     &                    KSEC4   ,KKEY    ,KTDLST  ,KTDEXP  ,
     &                    PVALUES ,CDNAMES ,CDUNITS ,CDVALS  ,
     &                    PIGLOBUF,KIGLOBUF,KIBUFMEL,
     &                    POGLOBUF,KOGLOBUF,KOBUFMEL,
     &                    KBUPROR ,KBUREPE ,KBUREPR ,
     &                    PIGLOSIM,KIGLOSIM,KSIMREP ,PSIMREP ,
     &                    KSIPROR ,KSIREPE ,
     &                    PIRWOCMA,KIRWOCMA,KOCMAREP,POCMAREP,KTABLE,
     &                    KOCMPROR,KOCMREPE,
     &                    POCMDDR1,POCMDDR2,
     &                    KOCMDDR1,KOCMDDR2,
     &                    POREPORT,POHEADER,POBODYE ,
     &                    KOREPORT,KOHEADER,KOBODYE ,
     &                    POGLOCMA,KOGLOCMA,
     &                    KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &                    KSATIDS ,KNOSATOB                          )

!**** SUBROUTINE MKCMAMPP- PARALLEL (MPP) MAKE CMA

!        D.VASILJEVIC     ECMWF     1/7/94
!        S.SAARINEN       ECMWF     4/5/96

!     PURPOSE
!     -------

!        MASTER ROUTINE FOR CMA CREATION

!**   INTERFACE
!     ---------

!        MKCMAMPP IS CALLED BY SUBROUTINE MAKECMA

!     METHOD
!     ------

!        FIRST RUN PRESET (LIKE I/O DEVICE, VARIABLE NUMBERS ETC.) IS
!     DONE. THAN THE INPUPT/OUTPUT FILES ARE INITIALISED. AFTER THAT A
!     MASTER BUFR PROCESSING ROUTINE (SCANBUFR) IS CALLED. FINALLY,
!     RUN IS FINISHED OFF.

!     EXTERNALS
!     ---------

!        INICMAIO - INIT. PROCESSING OF OUTPUT CMA FILE(S)
!        INICMAA  - INIT. PROCESSING OF AUX. CMA FILE(S)
!        INIIBUFF - INIT. PROCESSING OF INPUT BUFR FILE
!        INIOBUFF - INIT. PROCESSING OF OUTPUT BUFR FILE
!        INIISIMF - INIT. PROCESSING OF INPUT SIMULATED OBS. FILE
!        INIIOCMF - INIT. PROCESSING OF INPUT OLD CMA OBS. FILE
!        SCANBUFR - CMA CREARTION FROM BUFR DATA
!        SCANSIM  - CMA CREARTION FROM SIMULATED DATA
!        SCANOCMA - CMA CREARTION FROM OLD CMA DATA
!        IOREQ    - I/O REQUEST
!        BUFRSTA  - BUFR PROCESSING STATS.
!        SIMSTA   - SIM. OBS. PROCESSING STATS.
!        OCMASTA  - OLD CMA OBS. PROCESSING STATS.
!        CMASTA   - CMA CREATION PROCESSING STATS.
!        BUA2BUO  - AUX. BUFR TO OUTPUT BUFR
!        CMA2CMO  - AUX. CMA TO OUTPUT CMA
!        CMADDR   - CMA DDR CREATION
!        PRTDDR   - CMA DDR PRINT
!        FINIBUFF - FINISH PROCESSING OF INPUT BUFR FILE
!        FINOBUFF - FINISH PROCESSING OF OUTPUT BUFR FILE
!        FINISIMF - FINISH PROCESSING OF INPUT SIMULATED OBS. FILE
!        FINIOCMF - FINISH PROCESSING OF INPUT OLD CMA OBS. FILE
!        FINCMAIO - FINISH PROCESSING OF OUTPUT CMA FILE(S)
!        FINCMAA  - FINISH PROCESSING OF AUX. CMA FILE(S)

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXGIBUL ,NMXGRBUL ,
     &            NMXBR    ,NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPCVALS  ,LCONVF   ,LTOVSF   ,LATOVF   ,
     &            LSCATF   ,LSSMIF   ,LGEOSF   ,LAUXBF
      USE PARCMA   , ONLY : JPMXOCDL
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXSATS  ,NMXBEL   ,NMXHEL   ,NMXCRL   ,NMXDCL
      USE YOMOCMA  , ONLY : LOCMAF   ,NMXROCML ,NMXOCMRL ,NMXROWS
      USE YOMSIM   , ONLY : LSIMULF  ,NMXGISML ,NMXGRSML ,NMXSRL
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMMKCMA , ONLY : LIFDBACK
      USE YOMGLP   , ONLY : NMX6HTSL ,NO6HTSL  ,NOCMA
      USE COMDIA   , ONLY : LOPRCMD
      USE YOMCIOD  , ONLY : CCMAIO
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NCMAIO   ,NIORQTYP ,
     &            NFILETYP, lnewcmaio
      USE COMRUN   , ONLY : LMPP

#include "implic.h"

      INTERFACE
#include "getseqno_obsort.h"
      END INTERFACE

      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (NPCVALS)


!-----------------------------------------------------------------------

      REAL
     & PVALUES (NPVALS  )  ,  PBUFREP (NPBFLI  )  ,  PBUFSPL(NPBFLI  )

     & ,POCMDDR1(NMXDCL  )  ,  POCMDDR2(NMXDCL  )
     & ,POREPORT(NMXCRL  )  ,  POHEADER(NMXHEL  )  ,  POBODYE(NMXBEL  )

     & ,POGLOCMA(NMXGRCML)

     & ,PIGLOSIM(NMXGRSML)  ,  PSIMREP (NMXSRL  )

     & ,PIRWOCMA(NMXROCML)  ,  POCMAREP(NMXOCMRL)

     & ,POGLOBUF(NMXGRBUL)  ,  PIGLOBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFREP (NPBFLI  )  ,  KBUFSPL (NPBFLI  )
     & ,KSUP    (NPSUP   )  ,  KSEC0   (NPSEC0  )  ,  KSEC1  (NPSEC1  )
     & ,KSEC2   (NPSEC2  )  ,  KSEC3   (NPSEC3  )  ,  KSEC4  (NPSEC4  )
     & ,KKEY    (NPKEY   )

     & ,KTDLST  (NPELEM  )  ,  KTDEXP  (NPELEM  )

     & ,KOCMDDR1(NMXDCL  )  ,  KOCMDDR2(NMXDCL  )
     & ,KOREPORT(NMXCRL  )  ,  KOHEADER(NMXHEL  )  ,  KOBODYE(NMXBEL  )

     & ,KOGLOCMA(NMXGICML)

     & ,KIGLOSIM(NMXGISML)  ,  KSIMREP (NMXSRL  )

     & ,KIRWOCMA(NMXROCML)  ,  KOCMAREP(NMXOCMRL)

     & ,KOGLOBUF(NMXGIBUL)  ,  KIGLOBUF(NMXGIBUL)

     & ,KIBUFMEL(NMXBR   )  ,  KOBUFMEL(NMXBR   )

     & ,KBUPROR (NMXBST ,NMXBOT )
     & ,KBUREPE (NMXBST ,NMXBOT )
     & ,KBUREPR (NMXBST ,NMXBOT )

     & ,KSIPROR (NMXOCT ,NMXOTP )
     & ,KSIREPE (NMXOCT ,NMXOTP )

     & ,KOCMPROR(NMXOCT ,NMXOTP )
     & ,KOCMREPE(NMXOCT ,NMXOTP )

      INTEGER
     & KCMPROR (NMXOCT ,NMXOTP )
     & ,KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP )
     & ,KCMREPL (NMXOCT ,NMXOTP )

     & ,KTABLE  (NMXROWS        )

     & ,KSATIDS (NMXSATS        ) , KNOSATOB(NMXSATS)

!-----------------------------------------------------------------------

      integer NUM_SEQNOS
      integer, allocatable :: i_seqno_list(:)
!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PRESET/INITIALISE
!                       -----------------

!*
!-----------------------------------------------------------------------

!        2.             INITIALISE INPUT/OUTPUT OBS. FILES PROCESSING
!                       ---------------------------------------------


!*          2.0         PRESET


!*          2.0.1       BUFR FILES PRESENSE

      LLCONVF = .FALSE.
      LLTOVSF = .FALSE.
      LLATOVF = .FALSE.
      LLSCATF = .FALSE.
      LLSSMIF = .FALSE.
      LLGEOSF = .FALSE.
      LLAUXBF = .FALSE.
      LLSIMULF= .FALSE.
      DO JBF = 1 , NMX6HTSL
        IF(LCONVF (JBF)) THEN
          LLCONVF = .TRUE.
        ENDIF
        IF(LTOVSF (JBF)) THEN
          LLTOVSF = .TRUE.
        ENDIF
        IF(LATOVF (JBF)) THEN
          LLATOVF = .TRUE.
        ENDIF
        IF(LSCATF (JBF)) THEN
          LLSCATF = .TRUE.
        ENDIF
        IF(LSSMIF (JBF)) THEN
          LLSSMIF = .TRUE.
        ENDIF
        IF(LGEOSF (JBF)) THEN
          LLGEOSF = .TRUE.
        ENDIF
        IF(LAUXBF (JBF)) THEN
          LLAUXBF = .TRUE.
        ENDIF
        IF(LSIMULF(JBF)) THEN
          LLSIMULF= .TRUE.
        ENDIF
      ENDDO
         

!*          2.0.2       POINTERS/COUNTERS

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

      IIGLSIMP = 0
      INOISIMM = 0

      ISIMMESO = 0
      ISIMMEEO = 0

!*          2.0.3       SEQUENCE NUMBER LIST INITIALIZATION/COPY

      if (LMPP) then
         call getseqno_obsort(NOUT, NUM_SEQNOS)
      else
         NUM_SEQNOS = 0
      endif

      ALLOCATE(i_seqno_list(NUM_SEQNOS))

      if (LMPP) then
         call getseqno_obsort(NOUT, NUM_SEQNOS, i_seqno_list)
      endif


!*          2.1         INPUT BUFR FILES


!*          2.1.1       LOOP OVER TIME SLOTS

      DO JSLOT = 1 , NO6HTSL
        ISLOT = JSLOT

!*          2.1.2       CONVENTIONAL OR GTS DATA

        ICBUFMNS = ICBUFMNS + IBUFMESO
        ICBUFMNE = ICBUFMNE + IBUFMEEO
        IF(LCONVF(JSLOT))      THEN
          CALL INIIBUFF(CDRUN,'CONV OBS',
     &     ISLOT,  
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,ICBUFMNS,ICBUFMNE)
          IBUFMESO = ICBUFMNE
          IBUFMEEO = ICBUFMNE 
        ENDIF

!*          2.1.3       TOVS DATA

        ITBUFMNS = ITBUFMNS + IBUFMESO
        ITBUFMNE = ITBUFMNE + IBUFMEEO
        IF(LTOVSF(JSLOT))      THEN
          CALL INIIBUFF(CDRUN,'TOVS OBS',
     &     ISLOT,  
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,ITBUFMNS,ITBUFMNE)
          IBUFMESO = ITBUFMNE
          IBUFMEEO = ITBUFMNE 
        ENDIF

!*          2.1.4       ATOVS DATA

        IATBUFMNS= IATBUFMNS + IBUFMESO
        IATBUFMNE= IATBUFMNE + IBUFMEEO
        IF(LATOVF(JSLOT))      THEN
          CALL INIIBUFF(CDRUN,'ATOV OBS',
     &     ISLOT,  
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP ,
     &     KIBUFMEL,INOIBUFM,IATBUFMNS,IATBUFMNE)
          IBUFMESO = IATBUFMNE
          IBUFMEEO = IATBUFMNE 
        ENDIF

!*          2.1.5       ERS DATA

        ISBUFMNS = ISBUFMNS + IBUFMESO
        ISBUFMNE = ISBUFMNE + IBUFMEEO
        IF(LSCATF(JSLOT))      THEN
          CALL INIIBUFF(CDRUN,'SCAT OBS',
     &     ISLOT,  
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,ISBUFMNS,ISBUFMNE)
          IBUFMESO = ISBUFMNE
          IBUFMEEO = ISBUFMNE 
        ENDIF

!*          2.1.6       SSMI DATA

        ISBUFMNS = ISBUFMNS + IBUFMESO
        ISBUFMNE = ISBUFMNE + IBUFMEEO
        IF(LSSMIF(JSLOT))      THEN  
          CALL INIIBUFF(CDRUN,'SSMI OBS',
     &     ISLOT,  
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,ISBUFMNS,ISBUFMNE)
          IBUFMESO = ISBUFMNE
          IBUFMEEO = ISBUFMNE 
        ENDIF

!*          2.1.7       GEOS DATA

        IGBUFMNS = ISBUFMNS + IBUFMESO
        IGBUFMNE = ISBUFMNE + IBUFMEEO
        IF(LGEOSF(JSLOT))      THEN  
          CALL INIIBUFF(CDRUN,'GEOS OBS',
     &     ISLOT,  
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,IGBUFMNS,IGBUFMNE)
          IBUFMESO = IGBUFMNE
          IBUFMEEO = IGBUFMNE 
        ENDIF

!*          2.1.8       AUX. OBS.

        IABUFMNS = IABUFMNS + IBUFMESO
        IABUFMNE = IABUFMNE + IBUFMEEO
        IF(LAUXBF(JSLOT))      THEN
          CALL INIIBUFF(CDRUN,'AUX1 OBS',
     &     ISLOT,
     &     PIGLOBUF,KIGLOBUF,IIGLBUFP,
     &     KIBUFMEL,INOIBUFM,IABUFMNS,IABUFMNE)
          IBUFMESO = IABUFMNE
          IBUFMEEO = IABUFMNE
        ENDIF

!*          2.1.9       SIMULATED OBS.

        IF(LSIMULF(JSLOT))     THEN
          CALL INIISIMF(CDRUN   ,
     &     ISLOT   ,
     &     PSIMREP ,KSIMREP ,
     &     PIGLOSIM,KIGLOSIM,IIGLSIMP,INOISIMM)
        ENDIF

!*          2.1.10      OLD CMA OBS.

        IF(LOCMAF )            THEN
          CALL INIIOCMF(CDRUN   ,ISLOT   )
        ENDIF

!*          2.1.11      CLOSE THE LOOP

      ENDDO

!*          2.2         OUTPUT TEMPORARY FEEDBACK BUFR FILE

      IF(LIFDBACK)           THEN  
        IF(LLCONVF.OR.LLTOVSF.OR.LLATOVF.OR.
     &   LLSCATF.OR.LLSSMIF.OR.LLGEOSF.OR.
     &   LLAUXBF    ) THEN
!           DO 2201 JSLOT = 1 , NOTSL
          DO JSLOT = 1 , NOCMA
            ISLOT = JSLOT
            CALL INIOBUFF(CDRUN,'TEMP. BF',ISLOT)
          ENDDO
        ENDIF
      ENDIF

!*          2.3         CMA FILES


!*          2.3.1       LOOP OVER TIME SLOTS

!     DO 234 JSLOT = 1 , NOTSL
      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT

!*          2.3.2       AUX. CMA FILES

        IF(LBUFERIO)       THEN
          CALL INICMAA(CDRUN,'WRITE',ISLOT)
        ENDIF

!*          2.3.3       OUTPUT CMA FILES

        IDDRLEN = JPMXOCDL
        INOICMAR= 0
        IGLCMAP = 0
        CALL INICMAIO(CDRUN,ISLOT,
     &   POCMDDR1,KOCMDDR1,POCMDDR2,KOCMDDR2,IDDRLEN,
     &   POREPORT,KOREPORT,POGLOCMA,KOGLOCMA,
     &   IGLCMAP,INOICMAR)

        if (lnewcmaio) then
!--   In the initial CMA construction, to avoid rewind plus update of DDR,
!     we write CMA into two physical files ("bins"), of which the first
!     contains DDR and the second bin CMA-report data

           IUNIT = NCMAIO(ISLOT)
           CALL cma_bin_info(IUNIT, inumbins, ibinfactor)
           if (inumbins /= 2) then
              write(NOUT,*)
     $             '** ERROR in MKCMAMPP with the new CMA I/O **'
              write(NOUT,*)
     $             'No. of bins not equal to 2, but ', inumbins
              CALL endrun
           endif
!--   Adjust NCMAIO(ISLOT) in order to be able to write CMA-reports
!     to the second "bin" (= bin#1 in the new CMA I/O terminology) 
!     automatically.
           IUNIT = 1 * ibinfactor + mod(IUNIT,ibinfactor)
           NCMAIO(ISLOT) = IUNIT
        endif

!*          2.3.4       CLOSE THE LOOP

      ENDDO

!*          2.4         BUFR DEBUG FILES

      IF(LLCONVF.OR.LLTOVSF.OR.LLATOVF.OR.
     &   LLSCATF.OR.LLSSMIF.OR.LLGEOSF.OR.
     &   LLAUXBF    ) THEN

!*          2.4.1       BUFR DECODER

        CALL INIDEBDE(CDRUN,'WRITE')

!*          2.4.2       BUFR ENCODER

        CALL INIDEBEN(CDRUN,'WRITE')

!*          2.4.3       BUFR DECODER (FOR RANGE)

        CALL INIDEBRE(CDRUN,'WRITE')
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             CMA CREATION
!                       ------------


!*          3.1         PRESET BUFR MESSAGES SCAN


!*          3.1.1       PRESET MAX. CMA REPORT LENGTH

      IMXCMARL = 0

!*          3.1.2       PRE SET BUFR/SIM. OBS./OLD CMA  ACC. ARRAYS
!                       1. KBUPROR = NO. OF PROCESSED REPORTS  
!                       2. KBUREPE = NO. OF EXTRACTED REPORTS  
!                       3. KBUREPR = NO. OF RETREIVED REPORTS  
!                       4. KSIPROR = NO. OF PROCESSED REPORTS
!                       5. KSIREPE = NO. OF EXTRACTED REPORTS

      DO JBOT = 1 , NMXBOT
        DO JBST = 1 , NMXBST
          KBUPROR (JBST,JBOT) = 0
          KBUREPE (JBST,JBOT) = 0
          KBUREPR (JBST,JBOT) = 0
        ENDDO
      ENDDO

      DO JCOT = 1 , NMXOTP
        DO JCCT = 1 , NMXOCT
          KSIPROR (JCCT,JCOT) = 0
          KSIREPE (JCCT,JCOT) = 0
        ENDDO
      ENDDO

      DO JCOT = 1 , NMXOTP
        DO JCCT = 1 , NMXOCT
          KOCMPROR(JCCT,JCOT) = 0
          KOCMREPE(JCCT,JCOT) = 0
        ENDDO
      ENDDO

!*          3.1.3       PRE SET CMA ACCUMULATION ARRAYS
!                       1. ICMPROR = NO. OF PROCESSED REPORTS  
!                       2. ICMREPE = NO. OF EXTRACTED REPORTS  
!                       3. ICMREPR = NO. OF RETREIVED REPORTS  
!                       4. ICMREPL = REPORTS' LENGTHS

      DO JCOT = 1 , NMXOTP
        DO JCCT = 1 , NMXOCT
          KCMPROR (JCCT,JCOT) = 0
          KCMREPE (JCCT,JCOT) = 0
          KCMREPR (JCCT,JCOT) = 0
          KCMREPL (JCCT,JCOT) = 0
        ENDDO
      ENDDO

!*          3.1.4       INPUT BUFR/SIM. OBS. GLOBAL ARRAY LENGTH

      IIBUFARL = IIGLBUFP
      IISIMARL = IIGLSIMP

!*          3.1.5       INPUT BUFR/SIM. OBS. GLOBAL ARRAY INITIAL
!                       POSITION

      IIGLBUFP = 0
      IIGLSIMP = 0

!*          3.1.6       OUTPUT BUFR/CMA GLOBAL ARRAYS INITIAL POSITIONS

      IOGLBUFP = 0
      IOGLCMAP = 0

!*          3.1.7       NO. OF OUTPUT BUFR/CMA REPORTS/MASSAGES

      INOOBUFM = 0
      INOOCMAM = 0

!*          3.1.8       OUTPUT BUFR/CMA GLOBAL ARRAY LENGTHS

      IOCMAARL = 0
      IOBUFARL = 0

!*          3.1.9       UNIQUE BUFR MESSAGE  NOS. FROM TO

      IBUMUQNF = MAX(1,
     &               MIN(ICBUFMNS,ITBUFMNS,IEBUFMNS,ISBUFMNS,IABUFMNS))
      IBUMUQNT = MAX(ICBUFMNE,ITBUFMNE,IEBUFMNE,ISBUFMNE,IABUFMNE)

!*          3.1.10      UNIQUE SIM. OBS. MESSAGE  NOS. FROM TO

      ISIMUQNF = 1
      ISIMUQNT = INOISIMM

!*          3.1.11      CMA REPORT SEQUENCE NO. TO START FROM

      IREPSQN  = 0

!*          3.1.12      SCAT. INTERFACE NO SOLUTION COUNTER

      INOSOLUT = 0

!*          3.1.13      SAT. IDs AND NO.

      DO J0 = 1 , NMXSATS
        KSATIDS (J0) = 0
        KNOSATOB(J0) = 0
      ENDDO

!*          3.1.14      INITIALISE CMA DDRS

      IF(.NOT.LBUFERIO)       THEN
         if (lnewcmaio) then
!--          The new CMA I/O -approach:
!            Don't bother writing incomplete DDRs to the 
!            first bin (= bin#0) at all
         else
            CALL CMADDR(ISLOT   ,
     &           POCMDDR1,KOCMDDR1,POCMDDR2,KOCMDDR2,
     &           KCMPROR ,KCMREPE ,KCMREPL ,IMXCMARL, 
     &           KSATIDS ,KNOSATOB                   )
         endif
      ENDIF

!*          3.2         SCAN BUFR MESSAGES

      IF(LLCONVF.OR.LLTOVSF.OR.LLTOVSF.OR.
     &   LLSCATF.OR.LLSSMIF.OR.LLGEOSF.OR.
     &   LLAUXBF    ) THEN
        IREPSQN  = IBUMUQNF - 1
        write(NOUT,*) 
     &   'MKCMAMPP: Entering SCANBUFR :',
     &   IREPSQN, NUM_SEQNOS
        CALL SCANBUFR(CDRUN   ,
     &   KBUFREP ,PBUFREP ,KBUFSPL ,PBUFSPL ,
     &   KSUP    ,KSEC0   ,KSEC1   ,KSEC2   ,KSEC3   ,
     &   KSEC4   ,KKEY    ,KTDLST  ,KTDEXP  ,
     &   PVALUES ,CDNAMES ,CDUNITS ,CDVALS  ,
     &   PIGLOBUF,KIGLOBUF,IIBUFARL,IIGLBUFP,KIBUFMEL,
     &   INOIBUFM,IBUMUQNF,IBUMUQNT,
     &   POGLOBUF,KOGLOBUF,IOBUFARL,IOGLBUFP,KOBUFMEL,
     &   INOOBUFM,KBUPROR ,KBUREPE ,KBUREPR ,
     &   IREPSQN , 
     &   i_seqno_list, NUM_SEQNOS,
     &   INOSOLUT,
     &   POREPORT,POHEADER,POBODYE ,
     &   KOREPORT,KOHEADER,KOBODYE ,
     &   POGLOCMA,KOGLOCMA,IOCMAARL,IOGLCMAP,INOOCMAM,
     &   IMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &   KSATIDS ,KNOSATOB                            )
        write(NOUT,*) 
     &   'MKCMAMPP: Leaving SCANBUFR :',
     &   IREPSQN, NUM_SEQNOS
      ENDIF

!*          3.3         SCAN SIMULATED OBS. MESSAGES

      IF(LLSIMULF)        THEN
        CALL SCANSIM (CDRUN   ,
     &   KSIMREP ,PSIMREP ,
     &   PIGLOSIM,KIGLOSIM,IISIMARL,IIGLSIMP,
     &   INOISIMM,ISIMUQNF,ISIMUQNT,
     &   KSIPROR ,KSIREPE ,
     &   IREPSQN ,
     &   POREPORT,POHEADER,POBODYE ,
     &   KOREPORT,KOHEADER,KOBODYE ,
     &   POGLOCMA,KOGLOCMA,IOCMAARL,IOGLCMAP,INOOCMAM,
     &   IMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &   KSATIDS ,KNOSATOB                            )
      ENDIF

!*          3.4         SCAN OLD CMA OBS. MESSAGES

      IF(LOCMAF )         THEN
        CALL SCANOCMA(CDRUN   ,
     &   KOCMAREP,POCMAREP,
     &   PIRWOCMA,KIRWOCMA,KTABLE  ,
     &   KOCMPROR,KOCMREPE,
     &   IREPSQN ,
     &   POREPORT,POHEADER,POBODYE ,
     &   KOREPORT,KOHEADER,KOBODYE ,
     &   POGLOCMA,KOGLOCMA,IOCMAARL,IOGLCMAP,INOOCMAM,
     &   IMXCMARL,KCMPROR ,KCMREPE ,KCMREPR ,KCMREPL ,
     &   KSATIDS ,KNOSATOB                            )
      ENDIF

!*          3.5         OUTPUTS/STATISTICS

!     DO 359  JSLOT = 1 , NOTSL
      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT

!*          3.5.1       CMA DDRS CREATION/PRINT

        IF(.NOT.LBUFERIO)       THEN
          ILENIN   = NMXCRL
          ILENOUT  = ILENIN
          IUNIT    = NCMAIO(ISLOT)
          if (lnewcmaio) then
!--         The DDR update phase with the new CMA I/O:
!          (Re-)activate write of DDRs to the first bin (=bin#0)
             CALL cma_bin_info(IUNIT, inumbins, ibinfactor)
!--        Adjust NCMAIO(ISLOT) in order to be able to write DDRs
!           to the first "bin" (= bin#0) automatically
             IUNIT = 0 * ibinfactor + mod(IUNIT,ibinfactor)
             NCMAIO(ISLOT) = IUNIT
          else
             CLUNIT   = CCMAIO(ISLOT)
             IUNITS   = 0
             IORQTYP  = NIORQTYP(41)
             CLFILEN  = 'CMA'
             IFILETYP = NFILETYP( 4)
             CALL IOREQ(IORQTYP ,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            POREPORT,ILENIN  ,ILENOUT,IUNITS        )
          endif
        ENDIF
        CALL CMADDR(ISLOT   ,
     &   POCMDDR1,KOCMDDR1,POCMDDR2,KOCMDDR2,
     &   KCMPROR ,KCMREPE ,KCMREPL ,IMXCMARL, 
     &   KSATIDS ,KNOSATOB                   )
        IF(LOPRCMD)     THEN
          CALL PRTDDR('DDR 1',POCMDDR1,KOCMDDR1)
          CALL PRTDDR('DDR 2',POCMDDR2,KOCMDDR2)
        ENDIF

!*          3.5.2       CMA

        CALL CMA2CMO(POREPORT,KOREPORT,
     &   ISLOT   ,
     &   POGLOCMA,KOGLOCMA,IOCMAARL,INOOCMAM)

!*          3.5.3       BUFR

        IF(LIFDBACK)        THEN
          IF(LLCONVF.OR.LLTOVSF.OR.LLATOVF.OR.
     &     LLSCATF.OR.LLSSMIF.OR.LLGEOSF.OR.
     &     LLAUXBF    ) THEN
            CALL BUA2BUO(PBUFREP ,KBUFREP ,
     &                   ISLOT   ,
     &                   POGLOBUF,KOGLOBUF,IOBUFARL,
     &                   KOBUFMEL,INOOBUFM          )
          ENDIF
        ENDIF

!*          3.5.4       NO. OF BUFR PROCESSED/EXTRACTED/RETREIVED REP.

        IF(LLCONVF.OR.LLTOVSF.OR.LLTOVSF.OR.
     &   LLSCATF.OR.LLSSMIF.OR.LLSSMIF.OR.
     &   LLAUXBF    ) THEN
          CALL BUFRSTA(CDRUN,KBUPROR,KBUREPE,KBUREPR)
        ENDIF

!*          3.5.5       NO. OF SIM. OBS. PROCESSED/EXTRACTED REP.

        IF(LLSIMULF)    THEN
          CALL SIMSTA (CDRUN,KSIPROR,KSIREPE)
        ENDIF

!*          3.5.6       NO. OF OLD CMA PROCESSED/EXTRACTED REP.

        IF(LOCMAF )     THEN
          CALL OCMASTA(CDRUN,KOCMPROR,KOCMREPE)
        ENDIF

!*          3.5.7       NO. OF CMA  PROCESSED/EXTRACTED/RETREIVED REP.

        CALL CMASTA (CDRUN,KCMPROR,KCMREPE,KCMREPR,KCMREPL)

!*          3.5.8       NO. OF NO SCAT. SOLUTIONS

        WRITE(NOUT,'(''0NO. OF NO SCAT. SOLUTIONS:'',I10)') INOSOLUT

!*          3.5.9       CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF INPUT/OUTPUT FILES PROCESSING
!                       ----------------------------------------


!*          4.1         INPUT FILES


!*          4.1.1       LOOP OVER INPUT TIME SLOTS

      DO JSLOT = 1 , NO6HTSL
        ISLOT = JSLOT

!*          4.1.2       INPUT BUFR FILE (CONVENTIONAL OR GTS DATA)

        IF(LCONVF(JSLOT))      THEN
          CALL FINIBUFF(CDRUN,'CONV OBS',ISLOT)
        ENDIF

!*          4.1.3       INPUT TOVS BUFR FILE

        IF(LTOVSF(JSLOT))      THEN
          CALL FINIBUFF(CDRUN,'TOVS OBS',ISLOT)
        ENDIF

!*          4.1.4       INPUT ATOVS BUFR FILE

        IF(LATOVF(JSLOT))      THEN
          CALL FINIBUFF(CDRUN,'ATOV OBS',ISLOT)
        ENDIF

!*          4.1.5       INPUT ERS BUFR FILE

        IF(LSCATF(JSLOT))      THEN
          CALL FINIBUFF(CDRUN,'SCAT OBS',ISLOT)
        ENDIF

!*          4.1.6       INPUT SSMI BUFR FILE

        IF(LSSMIF(JSLOT))      THEN
          CALL FINIBUFF(CDRUN,'SSMI OBS',ISLOT)
        ENDIF

!*          4.1.7       INPUT GEOS BUFR FILE

        IF(LGEOSF(JSLOT))      THEN
          CALL FINIBUFF(CDRUN,'GEOS OBS',ISLOT)
        ENDIF

!*          4.1.8       INPUT AUX. BUFR FILE

        IF(LAUXBF(JSLOT))      THEN  
          CALL FINIBUFF(CDRUN,'AUX1 OBS',ISLOT)
        ENDIF

!*          4.1.9       INPUT SIMULATED DATA FILE

        IF(LSIMULF(JSLOT))     THEN
          CALL FINISIMF(CDRUN,ISLOT)
        ENDIF

!*          4.1.10      INPUT OLD CMA FILE

        IF(LOCMAF )            THEN
          CALL FINIOCMF(CDRUN,ISLOT)
        ENDIF

!*          4.1.11      CLOSE THE LOOP

      ENDDO

!*          4.2         AUX. BUFR FILE AS OUTPUT

      IF(LIFDBACK)           THEN  
        IF(LLCONVF.OR.LLTOVSF.OR.LLATOVF.OR.
     &   LLSCATF.OR.LLSSMIF.OR.LLGEOSF.OR.
     &   LLAUXBF    ) THEN
!           DO 4201 JSLOT = 1 , NOTSL
          DO JSLOT = 1 , NOCMA
            ISLOT = JSLOT
            CALL FINOBUFF(CDRUN,'TEMP. BF',ISLOT)
          ENDDO
        ENDIF
      ENDIF

!*          4.3         CMA FILE


!*          4.3.1       LOOP OVER OUTPUT TIME SLOTS

!     DO 434 JSLOT = 1 , NOTSL
      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT

!*          4.3.2       AUX CMA FILE

        IF(LBUFERIO)       THEN
          CALL FINCMAA(CDRUN,ISLOT)
        ENDIF

!*          4.3.3       OUTPUT CMA FILE

        CALL FINCMAIO(CDRUN,ISLOT)

!*          4.3.4       CLOSE THE LOOP

      ENDDO

!*          4.4         BUFR DEBUG FILES

      IF(LLCONVF.OR.LLTOVSF.OR.LLTOVSF.OR.
     &   LLSCATF.OR.LLSSMIF.OR.LLGEOSF.OR.
     &   LLAUXBF    ) THEN

!*          4.4.1       BUFR DECODER

        CALL FINDEBDE(CDRUN)

!*          4.4.2       BUFR ENCODER

        CALL FINDEBEN(CDRUN)

!*          4.4.3       BUFR DECODER

        CALL FINDEBRE(CDRUN)
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      if (ALLOCATED(i_seqno_list)) DEALLOCATE(i_seqno_list)

      RETURN
      END SUBROUTINE MKCMAMPP
