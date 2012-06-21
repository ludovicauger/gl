      SUBROUTINE SIMCONV (CDRUN   ,
     &                    PSIMREPI,KSIMREPI,
     &                    PIGLOSIM,KIGLOSIM,KISIMARL,KIGLSIMP,
     &                    KNOISIMM,KSIMUQNF,KSIMUQNT,
     &                    KSIPROR ,KSIREPE ,
     &                    PSIMREPO,KSIMREPO                   )

!**** SUBROUTINE SIMCONV  - CONVERT INPUT SIMULATED DATA

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        PROCESS INPUT SIMULATED DATA

!**   INTERFACE
!     ---------

!        CALL SIMCONV (CDRUN   ,
!                      KSIMREPI,PSIMREPI,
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
!           KSIMREPI = INPUT SIM. OBS. MESSAGE
!           PSIMREPI = INPUT SIM. OBS. MESSAGE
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

!        SIMCONV  IS CALLED BY TOOLS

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


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
      USE YOMSIM   , ONLY : LISIMMER ,NMXGISML ,NMXGRSML ,NMXSRL   ,
     &            NMXSRLB
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSIRLN   ,NSIOTP   ,NSICTP   ,
     &            NSILEV   ,NSIMBEL  ,NSIPPP   ,NSIPRL   ,NSIUVL   ,
     &            NSIVVL   ,NSIHVL   ,NSITVL   ,NSITDVL  ,NSIPWVL  ,
     &            NSIRAVL  ,NSIMBELB ,NSIPPPB  ,NSIPRLB  ,NSIDDUB  ,
     &            NSIFFVB  ,NSIHHB   ,NSITTB   ,NSITDB   ,NSIPWCB  ,
     &            NSIRADB
      USE YOMGLP   , ONLY : NO6HTSL  ,NOSFPTS
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            RMDISIM  ,EPSMAC
      USE YOMCIOD  , ONLY : CSIMUIO
      USE YOMIOD   , ONLY : NOUT     ,NSIMUIO  ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & PSIMREPI(NMXSRL  )  ,  PSIMREPO(NMXSRLB  )

     & ,PIGLOSIM(NMXGRSML)


!-----------------------------------------------------------------------

      INTEGER
     & KSIMREPI(NMXSRL         ) , KSIMREPO(NMXSRLB        )

     & ,KSIPROR (NMXOCT ,NMXOTP ) , KSIREPE (NMXOCT ,NMXOTP )

     & ,KIGLOSIM(NMXGISML       )

!-----------------------------------------------------------------------

#include "stmfun.h"

!*       1.             PRESET
!                       ------


!*          1.0         OUTPUT TIME SLOT

      ISLOT  = 1
      ISLOTI = ISLOT
      ISLOTO = ISLOTI + 1

!*          1.1         SIMULATED OBS. MESSAGES TO BE PROCESSED

      IF(LISIMMER)                     THEN
        WRITE(NOUT,'(''0SUBROUTINE SIMCONV'')')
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
      CALL GETISIMR(PSIMREPI,KSIMREPI,ILEN    ,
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


!*          2.4.1       SIM. OBS./CODE TYPE

      ISOBTYP = NINT(PSIMREPI(NSIOTP))
      ISCDTYP = NINT(PSIMREPI(NSICTP))
      CALL CMOCTMAP('CODETOSQ',NOUT,ISOBTYP,ISCDTYP,ISOTSQN,ISCDSQN)

!*          2.4.2       BUFR OBS./CODE TYPE

!     IBOBTYP = ISOBTYP
!     IBCDTYP = ISCDTYP
      CALL CMA2BUFT(ISOBTYP,ISCDTYP,IBOBTYP,IBCDTYP)

!*          2.5         UPDATE SIM. OBS. PROCESSED COUNTER

      KSIPROR(ISCDSQN ,ISOTSQN ) = KSIPROR(ISCDSQN ,ISOTSQN ) + 1
!*
!-----------------------------------------------------------------------

!        3.             PROCESS INPUT SIM. OBS. REPORTS
!                       -------------------------------


!*          3.0         PRESET


!*          3.0.1       SWITCHES/COUNTERS

      LLTAKEN  = .TRUE.

!*          3.0.2       OUTPUT SIM. OBS. HEADER

      DO JCH = 1 , NSIMHEL
        PSIMREPO(JCH) = PSIMREPI(JCH)
      ENDDO

      PSIMREPO(NSIOTP) = IBOBTYP
      PSIMREPO(NSICTP) = IBCDTYP

!*          3.0.3       FIND OUT: HOW MANY LEVELS

      ILEVELS = 0
      IF(PSIMREPI(NSILEV ).NE.RMDISIM) THEN
        ILEVELS = NINT(PSIMREPI(NSILEV ))
      ENDIF
      PSIMREPO(NSIRLN) = NSIMHEL + ILEVELS*NSIMBELB

      IUNIT    = NSIMUIO(ISLOTO)
      CLUNIT   = CSIMUIO(ISLOTO)
      IUNITS   = 0
      IORQTYP  = NIORQTYP(21)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 6)
      ILENIN   = NSIMHEL
      ILENOUT  = ILENIN
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &           PSIMREPO         ,ILENIN  ,ILENOUT,IUNITS)

!*          3.0.4       START THE LOOP OVER LEVELS

      IPOSI    = NSIMHEL - NSIMBEL
      IPOSO    = NSIMHEL - NSIMBELB
      DO JLEV = 1 , ILEVELS
        IPOSI    = IPOSI + NSIMBEL
        IPOSO    = IPOSO + NSIMBELB

!*          3.0.5       PRESET LEVEL TO MISSING IND.

        DO JSM = 1 , NSIMBELB
          PSIMREPO(IPOSO+JSM) = RMDISIM
        ENDDO

!*          3.0.6       PRESSURE WORDS

        PSIMREPO(IPOSO+NSIPPPB) =  PSIMREPI(IPOSI+NSIPPP)
        PSIMREPO(IPOSO+NSIPRLB) =  PSIMREPI(IPOSI+NSIPRL)

!*          3.1         SYNOP

        IF(ISOBTYP.EQ.NSYNOP)          THEN

!*          3.1.1       WIND

          ZDD  = RMDISIM
          ZFF  = RMDISIM
          IF(PSIMREPI(IPOSI+NSIUVL).EQ.RMDISIM.OR.
     &     PSIMREPI(IPOSI+NSIVVL).EQ.RMDISIM    )   THEN
            ZDD  = RMDISIM
            ZFF  = RMDISIM
          ELSE
            ZU = PSIMREPI(IPOSI+NSIUVL)
            ZV = PSIMREPI(IPOSI+NSIVVL)
            CALL UV2SD(ZU,ZV,ZFF,ZDD)
          ENDIF
          PSIMREPO(IPOSO+NSIDDUB) = ZDD
          PSIMREPO(IPOSO+NSIFFVB) = ZFF

!*          3.1.2       HEIGHT

          PSIMREPO(IPOSO+NSIHHB ) = PSIMREPI(IPOSI+NSIHVL )

!*          3.1.3       TMPERATURE

          PSIMREPO(IPOSO+NSITTB ) = PSIMREPI(IPOSI+NSITVL )

!*          3.1.4       DEW POINT

          PSIMREPO(IPOSO+NSITDB ) = PSIMREPI(IPOSI+NSITDVL)

!*          3.2         AIREP

        ELSEIF(ISOBTYP.EQ.NAIREP)     THEN

!*          3.2.1       WIND

          ZDD  = RMDISIM
          ZFF  = RMDISIM
          IF(PSIMREPI(IPOSI+NSIUVL).EQ.RMDISIM.OR.
     &     PSIMREPI(IPOSI+NSIVVL).EQ.RMDISIM    )   THEN
            ZDD  = RMDISIM
            ZFF  = RMDISIM
          ELSE
            ZU = PSIMREPI(IPOSI+NSIUVL)
            ZV = PSIMREPI(IPOSI+NSIVVL)
            CALL UV2SD(ZU,ZV,ZFF,ZDD)
          ENDIF
          PSIMREPO(IPOSO+NSIDDUB) = ZDD
          PSIMREPO(IPOSO+NSIFFVB) = ZFF

!*          3.2.2       TMPERATURE

          PSIMREPO(IPOSO+NSITTB ) = PSIMREPI(IPOSI+NSITVL )

!*          3.3         SATOB

        ELSEIF(ISOBTYP.EQ.NSATOB)     THEN

!*          3.3.1       WIND

          ZDD  = RMDISIM
          ZFF  = RMDISIM
          IF(PSIMREPI(IPOSI+NSIUVL).EQ.RMDISIM.OR.
     &     PSIMREPI(IPOSI+NSIVVL).EQ.RMDISIM    )   THEN
            ZDD  = RMDISIM
            ZFF  = RMDISIM
          ELSE
            ZU = PSIMREPI(IPOSI+NSIUVL)
            ZV = PSIMREPI(IPOSI+NSIVVL)
            CALL UV2SD(ZU,ZV,ZFF,ZDD)
          ENDIF
          PSIMREPO(IPOSO+NSIDDUB) = ZDD
          PSIMREPO(IPOSO+NSIFFVB) = ZFF

!*          3.4         DRIBU

        ELSEIF(ISOBTYP.EQ.NDRIBU)     THEN

!*          3.4.1       WIND

          ZDD  = RMDISIM
          ZFF  = RMDISIM
          IF(PSIMREPI(IPOSI+NSIUVL).EQ.RMDISIM.OR.
     &     PSIMREPI(IPOSI+NSIVVL).EQ.RMDISIM    )   THEN
            ZDD  = RMDISIM
            ZFF  = RMDISIM
          ELSE
            ZU = PSIMREPI(IPOSI+NSIUVL)
            ZV = PSIMREPI(IPOSI+NSIVVL)
            CALL UV2SD(ZU,ZV,ZFF,ZDD)
          ENDIF
          PSIMREPO(IPOSO+NSIDDUB) = ZDD
          PSIMREPO(IPOSO+NSIFFVB) = ZFF

!*          3.4.2       TMPERATURE

          PSIMREPO(IPOSO+NSITTB ) = PSIMREPI(IPOSI+NSITVL )

!*          3.5         TEMP

        ELSEIF(ISOBTYP.EQ.NTEMP )     THEN

!*          3.5.1       WIND

          ZDD  = RMDISIM
          ZFF  = RMDISIM
          IF(PSIMREPI(IPOSI+NSIUVL).EQ.RMDISIM.OR.
     &     PSIMREPI(IPOSI+NSIVVL).EQ.RMDISIM    )   THEN
            ZDD  = RMDISIM
            ZFF  = RMDISIM
          ELSE
            ZU = PSIMREPI(IPOSI+NSIUVL)
            ZV = PSIMREPI(IPOSI+NSIVVL)
            CALL UV2SD(ZU,ZV,ZFF,ZDD)
          ENDIF
          PSIMREPO(IPOSO+NSIDDUB) = ZDD
          PSIMREPO(IPOSO+NSIFFVB) = ZFF

!*          3.5.2       HEIGHT

          PSIMREPO(IPOSO+NSIHHB ) = PSIMREPI(IPOSI+NSIHVL )

!*          3.5.3       TMPERATURE

          PSIMREPO(IPOSO+NSITTB ) = PSIMREPI(IPOSI+NSITVL )

!*          3.5.4       DEW POINT

          PSIMREPO(IPOSO+NSITDB ) = PSIMREPI(IPOSI+NSITDVL)

!*          3.6         PILOTS

        ELSEIF(ISOBTYP.EQ.NPILOT)     THEN

!*          3.6.1       WIND

          ZDD  = RMDISIM
          ZFF  = RMDISIM
          IF(PSIMREPI(IPOSI+NSIUVL).EQ.RMDISIM.OR.
     &     PSIMREPI(IPOSI+NSIVVL).EQ.RMDISIM    )   THEN
            ZDD  = RMDISIM
            ZFF  = RMDISIM
          ELSE
            ZU = PSIMREPI(IPOSI+NSIUVL)
            ZV = PSIMREPI(IPOSI+NSIVVL)
            CALL UV2SD(ZU,ZV,ZFF,ZDD)
          ENDIF
          PSIMREPO(IPOSO+NSIDDUB) = ZDD
          PSIMREPO(IPOSO+NSIFFVB) = ZFF

!*          3.6.2       HEIGHT

          PSIMREPO(IPOSO+NSIHHB ) = PSIMREPI(IPOSI+NSIHVL )

!*          3.7         SATEM(TOVS)

        ELSEIF(ISOBTYP.EQ.NSATEM)     THEN

!*          3.7.1       TMPERATURE

          PSIMREPO(IPOSO+NSITTB ) = PSIMREPI(IPOSI+NSITVL )

!*          3.7.2       PWC

          PSIMREPO(IPOSO+NSIPWCB) = PSIMREPI(IPOSI+NSIPWVL)

!*          3.7.3       RADIANCE

          PSIMREPO(IPOSO+NSIRADB) = PSIMREPI(IPOSI+NSIRAVL)

!*          3.8         PAOB

        ELSEIF(ISOBTYP.EQ.NPAOB )     THEN

!*          3.9         SCAT

        ELSEIF(ISOBTYP.EQ.NSCATT)     THEN

!*          3.10        RAW RADIANCES

        ELSEIF(ISOBTYP.EQ.NRARAD)     THEN

!*          3.11        UNKNOWN SIM. OBS. TYPE

        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE SIMCONV '')')
          WRITE(NOUT,'('' UNKNOWN SIM. OBS. TYPE'')')
          WRITE(NOUT,'('' SIM. OBS. TYPE: '',I10)') ISOBTYP
          CALL ENDRUN
        ENDIF

!*          3.12        WRITE OUT

        IUNIT    = NSIMUIO(ISLOTO)
        CLUNIT   = CSIMUIO(ISLOTO)
        IUNITS   = 0
        IORQTYP  = NIORQTYP(21)
        CLFILEN  = 'ORDINARY'
        IFILETYP = NFILETYP( 6)
        ILENIN   = NSIMBELB
        ILENOUT  = ILENIN
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &   PSIMREPO(IPOSO+1),ILENIN  ,ILENOUT,IUNITS)

!*          3.13        CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!        4.             ADD REPORT ONTO A FILE OR A COLLECTION ARRAY
!                       --------------------------------------------

      IF(.NOT.LLTAKEN)                               GO TO 5

!*          4.1         STATISTICS ON EXTRACTED REPORTS

      KSIREPE(ISCDSQN ,ISOTSQN ) = KSIREPE(ISCDSQN ,ISOTSQN ) + 1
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
      END SUBROUTINE SIMCONV
