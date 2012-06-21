      SUBROUTINE SETCOM(CDRUN)

!**** SUBROUTINE SETCOM - DEFINE GENERAL COMMON VARIABLES

!        D. VASILJEVIC   ECMWF     05/9/94

!     PURPOSE
!     -------

!        DEFINE GENERAL COMMON VARIABLES

!**   INTERFACE
!     ---------

!        CALL SETCOM(CDRUN)
!     WHERE:
!           CDRUN = RUN NAME

!        SETCOM IS CALLED FROM SUBROUTINES


!**   EXTERNALS
!     ---------

!        ENDRUN   - ABORT
!        SETCOMCM - SET CMA SHARED COMMON VARIABLES
!        READNL   - NAMELIST READ
!        CCSETCM  - CROSS-CHECK CMA SHARED COMMON VARIABLES
!        SETCOMBU - SET BUFR SHARED COMMON VARIABLES
!        CCSETBU  - CROSS-CHECK BUFR SHARED COMMON VARIABLES

!**   METHOD
!     ------

!        GENERAL COMMON VARIABLES ARE DEFINED.

!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPXTSL   ,JPXCMA
      USE YOMCMA   , ONLY : NMXTOCH  ,NMXATOCH ,NMXSSMCH ,NMXCRL   ,
     &            NMXTRMCH
      USE PAROCMA  , ONLY : JPXOCMDL ,JPXGLOCM ,JPXROCML ,JPXOCMRL ,
     &            JPXOCMHL ,JPXOCMBL ,JPMXROWS
      USE YOMOCMA  , ONLY : NMXOCMDL ,NMXGLOCL ,NMXROCML ,NMXOCMRL ,
     &            NMXOCMHL ,NMXOCMBL ,NMXROWS  ,NINLEN
      USE PARBUFR  , ONLY : JPX6HTSL ,JPXBFPTS ,JPXBF    ,JPMXBSTN
      USE COMBUFR  , ONLY : NPPLELM  ,NPPLPKT  ,NPPLPFM  ,
     &            NBUFCELM ,NBUFCPKT ,NBUFCPFM
      USE PARSIM   , ONLY : JPMXGISL ,JPMXGRSL ,JPMXISRL ,JPMXISHL ,
     &            JPMXISBL ,JPMXSBBL
      USE YOMSIM   , ONLY : NMXGISML ,NMXGRSML ,NMXSRL   ,NMXSHEL  ,
     &            NMXSBEL  ,NMXSRLB
      USE YOMOERR  , ONLY : NMXESTLV ,NMXESTLY ,NMXEAREA
      USE YOMLVLY  , ONLY : NMXSTLV  ,NMXLAYER
      USE PARSORT  , ONLY : JPXSORTO
      USE YOMSORT  , ONLY : NMXSORTO
      USE YOMGLP   , ONLY : NMX6HTSL ,NMXBFPTS ,NMXSFPTS ,NMXCFPTS ,
     &            NMXTSL   ,NMXCMA   ,NMXBF
      USE PARMDL   , ONLY : JPXSDDRL
      USE YOMMDL   , ONLY : NMXSDDRL
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN
!*
!-----------------------------------------------------------------------

!        0.         CHECK RUN TYPE
!                   --------------

      IF(CDRUN.EQ.'MAKE CMA'.OR.
     &   CDRUN.EQ.'TOOLS'   .OR.
     &   CDRUN.EQ.'BUFDBACK'.OR.
     &   CDRUN.EQ.'CMFDBACK'    )                      GO TO 1
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
      WRITE(NOUT,'('' UNKNOWN RUN TYPE:'',A)') CDRUN
      CALL ENDRUN
!*
!-----------------------------------------------------------------------

!        1.         CMA GENERAL COMMON VARIABLES
!                   ----------------------------

 1    CONTINUE

!*          1.1   SHARED VARIABLES

      CALL SETCOMCM(NOUT)

!*          1.7.1   TOVS/LEVEL-1C CHANNELS


!*          1.7.1.1 MAX. NO. TOVS CHANNELS

      NMXTOCH  =       27

!*          1.7.1.2 MAX. NO. OF TOVS MSU CHANNELS


!*          1.7.1.3 MAX. NO. OF TOVS SSU CHANNELS


!*          1.7.1.4 MAX. NO. LEVEL-1C  CHANNELS

      NMXATOCH =       20

!*          1.7.1.5 MAX. NO. OF LEVEL-1C MSU CHANNELS


!*          1.7.1.6 MAX. NO. OF LEVEL-1C SSU CHANNELS


!*          1.7.2   SSMI CHANNELS

      NMXSSMCH =        7

!*          1.7.3   TRMM CHANNELS

      NMXTRMCH =        9

!*          1.16    INITIAL LENGTH OF CMA

      NINLEN=1

!*          1.17    MAX. NO. OF STANDARD LEVELS/LAYERS

      NMXSTLV  =      15
      NMXLAYER =      14

!*          1.18    MAX. NO. OF OBS. ERROR AREAS AND LEVELS

      NMXEAREA =       3
      NMXESTLV =  NMXSTLV
      NMXESTLY =  NMXLAYER

!*          1.20    GET NAMELIST VALUES

      CALL READNL('NAMCMA')

!*          1.21    CROSS CHECK VALUES

      CALL CCSETCM(NOUT)
!*
!-----------------------------------------------------------------------

!        2.         BUFR GENERAL COMMON VARIABLES
!                   -----------------------------


!*          2.1   SHARED VARIABLES

      CALL SETCOMBU(NOUT)

!*          2.4.1   GET NAMELIST VALUES

      CALL READNL('NAMBUFR')

!*          2.4.2 WORK OUT MAX. VALUES

      NPPLELM = 0
      NPPLPKT = 0
      NPPLPFM = 0
      DO JME = 0,JPMXBSTN
        IF(NBUFCELM(JME).GT.NPPLELM) THEN
          NPPLELM = NBUFCELM(JME)
        ENDIF
      ENDDO
      DO JMT = 0,JPMXBSTN
        IF(NBUFCPKT(JMT).GT.NPPLPKT) THEN
          NPPLPKT = NBUFCPKT(JMT)
        ENDIF
      ENDDO
      DO JMF = 0,JPMXBSTN
        IF(NBUFCPKT(JMF).GT.      1) THEN
          NPPLPFM = NPPLPFM + NBUFCPFM(JMF)
        ENDIF
      ENDDO

!*          2.5     CROSS CHECK VALUES

      CALL CCSETBU(NOUT)
!*
!-----------------------------------------------------------------------

!        3.         SIM. OBS. GENERAL COMMON VARIABLES
!                   ----------------------------------


!*          3.1     LENGTH OF VARIOUS SIM. OBS. RELATED ARRAYS

      NMXGISML=        1
      NMXGRSML=   136000
      NMXSRL  =     1360
      NMXSHEL =       10
      NMXSBEL =       27
      NMXSRLB =     1360

!*          3.1.1   GET NAMELIST VALUES

      CALL READNL('NAMSIM')

!*          3.2     CROSS CHECK VALUES

      IF(NMXGISML.GT.JPMXGISL)     THEN
        WRITE(NOUT,'(''0WARNING IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. FOR SIM. OBS. INTEGER GLOBAL ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXGISML
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPMXGISL
!        CALL ENDRUN
      ENDIF

      IF(NMXGRSML.GT.JPMXGRSL)     THEN
        WRITE(NOUT,'(''0WARNING IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. FOR SIM. OBS. REAL GLOBAL ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXGRSML
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPMXGRSL
!        CALL ENDRUN
      ENDIF

      IF(NMXSRL .GT.JPMXISRL)     THEN
        WRITE(NOUT,'(''00WARNING IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF SIM. OBS. REPORT ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXSRL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPMXISRL
!        CALL ENDRUN
      ENDIF

      IF(NMXSHEL .GT.JPMXISHL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF SIM. OBS. HEADER ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXSHEL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPMXISHL
        CALL ENDRUN
      ENDIF

      IF(NMXSBEL .GT.JPMXISBL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF SIM. OBS. BODY ENTRY ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXSBEL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPMXISBL
        CALL ENDRUN
      ENDIF

      IF(NMXSRLB .GT.JPMXSBBL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF SIM. OBS. REPOR FOR'',
     &   '' BUFRISATION TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXSRLB
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPMXSBBL
        CALL ENDRUN
      ENDIF

!*          3.3     PRINT VALUES

      WRITE(NOUT,'(''0SUBROUTINE SETCOM; SIM. OBS. SETUP RELATED'',
     &             '' VALUES:'')')
      WRITE(NOUT,'('' MAX. LEN. OF M.R. INT. ARRAY   :'',I10)') NMXGISML
      WRITE(NOUT,'('' MAX. LEN. OF M.R. REAL ARRAY   :'',I10)') NMXGRSML
      WRITE(NOUT,'('' MAX. LEN. OF REPORT ARRAY      :'',I10)') NMXSRL
      WRITE(NOUT,'('' MAX. LEN. OF HEADER ARRAY      :'',I10)') NMXSHEL
      WRITE(NOUT,'('' MAX. LEN. OF BODY ENTRY ARRAY  :'',I10)') NMXSBEL
!*
!-----------------------------------------------------------------------

!        4.         OLD CMA OBS. GENERAL COMMON VARIABLES
!                   -------------------------------------


!*          4.1     LENGTH OF VARIOUS OLD CMA RELATED ARRAYS

      NMXOCMDL=      512
      NMXGLOCL= 12000000
      NMXROCML=   300000
      NMXOCMRL=    34200
      NMXOCMHL=       17
      NMXOCMBL=       19
      NMXROWS =      321

!*          4.2     CROSS CHECK VALUES

      IF(NMXOCMDL.GT.JPXOCMDL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF OLD CMA DDR'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXOCMDL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPXOCMDL
        CALL ENDRUN
      ENDIF

      IF(NMXGLOCL.GT.JPXGLOCM)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. GLOBAL LEN. FOR OLD CMA OUTPUT ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXGLOCL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPXGLOCM
        CALL ENDRUN
      ENDIF

      IF(NMXROCML.GT.JPXROCML)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. FOR OLD CMA INPUT ROW ARRAY'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXROCML
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPXROCML
        CALL ENDRUN
      ENDIF

      IF(NMXOCMRL.GT.JPXOCMRL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF OLD CMA OBS. REPORT TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXOCMRL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPXOCMRL
        CALL ENDRUN
      ENDIF

      IF(NMXOCMHL.GT.JPXOCMHL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF OLD CMA OBS. HEADER TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXOCMHL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPXOCMHL
        CALL ENDRUN
      ENDIF

      IF(NMXOCMBL.GT.JPXOCMBL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF         OLD CMA OBS. BODY TOO 
     &   BIG'')')
        WRITE(NOUT,'('' SET MAX. LEN.:'',I10)') NMXOCMBL
        WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') JPXOCMBL
        CALL ENDRUN
      ENDIF

      IF(NMXROWS .GT.JPMXROWS)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OF OLD CMA ROWS TOO BIG'')')
        WRITE(NOUT,'('' SET MAX. NO. :'',I10)') NMXROWS
        WRITE(NOUT,'('' EXPECTED NO. :'',I10)') JPXOCMBL
        CALL ENDRUN
      ENDIF

!*          4.3     PRINT VALUES

      WRITE(NOUT,'(''0SUBROUTINE SETCOM; OLD CMA OBS. SETUP RELATED'',
     &             '' VALUES:'')')
      WRITE(NOUT,'('' MAX. LEN. OF INPUT ROW ARRAY   :'',I10)') NMXROCML
      WRITE(NOUT,'('' MAX. LEN. OF BODY ENT.         :'',I10)') NMXOCMBL
      WRITE(NOUT,'('' MAX. LEN. OF HEADER            :'',I10)') NMXOCMHL
      WRITE(NOUT,'('' MAX. LEN. OF REPORT            :'',I10)') NMXOCMRL
      WRITE(NOUT,'('' MAX. NO. OF ROWS               :'',I10)') NMXROWS
!*
!-----------------------------------------------------------------------

!        5.         OTHER GENERAL COMMON VARIABLES
!                   ------------------------------


!*          5.1     MAX. NO. OF INPUTS/OUTPUTS FOR MAKECMA


!*          5.1.1   MAX. NO. OF INPUT/OUTPUT
!                   1.  6HR PERIOD TIME SLOTS
!                   2.  BUFR FILES PER 6HR TIME SLOT
!                   3.  SIM. OBS. FILES PER 6HR TIME SLOT
!                   4.  OLD CMA OBS. FILES PER 6HR TIME SLOT

      NMX6HTSL=        5
      NMXBFPTS=        7
      NMXSFPTS=        1
      NMXCFPTS=        1
      IF(CDRUN.EQ.'MAKE CMA')         THEN
        NMX6HTSL=        5
        NMXBFPTS=        7
        NMXSFPTS=        1
        NMXCFPTS=        1
      ELSEIF(CDRUN.EQ.'TOOLS')       THEN
        NMX6HTSL=        1
        NMXBFPTS=        7
        NMXSFPTS=        0
        NMXCFPTS=        0
      ELSEIF(CDRUN.EQ.'BUFDBACK')    THEN
        NMX6HTSL=        5
        NMXBFPTS=        7
        NMXSFPTS=        0
        NMXCFPTS=        0
      ELSEIF(CDRUN.EQ.'CMFDBACK')    THEN
        NMX6HTSL=        5
        NMXBFPTS=        0
        NMXSFPTS=        0
        NMXCFPTS=        1
      ENDIF

!*          5.1.2   MAX. NO. OF INPUT/OUTPUT
!                   1.  OUTPUT TIME SLOTS
!                   2.  CMA's
!                   3.  BUFR's

      NMXTSL  =        1
      NMXCMA  =        1
      NMXBF   =        6
      IF(CDRUN.EQ.'MAKE CMA')         THEN
        NMXTSL  =        1
        NMXCMA  =        1
        NMXBF   =        6
      ELSEIF(CDRUN.EQ.'TOOLS')       THEN
        NMXTSL  =        1
        NMXCMA  =        1
        NMXBF   =        1
      ELSEIF(CDRUN.EQ.'BUFDBACK')    THEN
        NMXTSL  =        1
        NMXCMA  =        1
        NMXBF   =        6
      ELSEIF(CDRUN.EQ.'CMFDBACK')    THEN
        NMXTSL  =        1
        NMXCMA  =        1
        NMXBF   =        1
      ENDIF

!*          5.1.3   MAX. NO. OF OLD CMA OBS. FOR SORT

      NMXSORTO   = 100000

!*          5.1.4   MAX. LEN. OF MODEL SPECTRAL FILE DDR

      NMXSDDRL   =   3072

!*          5.1.5   CROSS-CHECK

      IF(NMX6HTSL.GT.JPX6HTSL)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. 6HR TIME SLOTS TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMX6HTSL
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPX6HTSL
        CALL ENDRUN
      ENDIF

      IF(NMXBFPTS.GT.JPXBFPTS)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OF BUFR FILES PER'',
     &   '' 6HR TIME SLOT TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXBFPTS
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXBFPTS
        CALL ENDRUN
      ENDIF

      IF(NMXSFPTS.GT.JPXBFPTS)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. SIM. OBS. FILES'',
     &   '' PER 6HR TIME SLOT TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXSFPTS
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXBFPTS
        CALL ENDRUN
      ENDIF

      IF(NMXCFPTS.GT.JPXBFPTS)     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OLD CMA FILES'',
     &   '' PER 6HR TIME SLOT TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXCFPTS
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXBFPTS
        CALL ENDRUN
      ENDIF

      IF(NMXTSL  .GT.JPXTSL  )     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OF MAKECMA/FEEDBACK OUTPUT/INPUT'',
     &   '' TIME SLOTS TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXTSL
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXTSL
        CALL ENDRUN
      ENDIF

      IF(NMXCMA  .GT.JPXCMA  )     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OF MAKECMA/FEEDBACK OUTPUT/INPUT'',
     &   '' CMA FILES TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXCMA
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXCMA
        CALL ENDRUN
      ENDIF

      IF(NMXBF   .GT.JPXBF  )     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OF MAKECMA/FEEDBACK OUTPUT/INPUT'',
     &   '' BUFR FILES TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXBF
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXBF
        CALL ENDRUN
      ENDIF

      IF(NMXSORTO.GT.JPXSORTO)    THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. NO. OF OBS. FOR SORT'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXSORTO
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXSORTO
        CALL ENDRUN
      ENDIF

      IF(NMXSDDRL.GT.JPXSDDRL)    THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SETCOM'')')
        WRITE(NOUT,'('' MAX. LEN. OF MODEL SPECTRAL FILE DDR'',
     &   '' TOO BIG'')')
        WRITE(NOUT,'('' MAX. NO. SET     :'',I10)') NMXSDDRL
        WRITE(NOUT,'('' MAX. NO. EXPECTED:'',I10)') JPXSDDRL
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.         RETURN
!                   ------

      RETURN
      END SUBROUTINE SETCOM
