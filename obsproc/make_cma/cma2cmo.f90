      SUBROUTINE CMA2CMO(PREPORT ,KREPORT ,
     &                   KSLOT   ,
     &                   PGLOBCMA,KGLOBCMA,KCMAARL,KNOCMAR)

!**** SUBROUTINE CMA2CMO - CREATE FINAL OUTPUT CMA FILE

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        CREATE FINAL OUTPUT CMA FILE

!**   INTERFACE
!     ---------

!        CALL CMA2CMO(PREPORT,KREPORT  ,
!                     KSLOT   ,
!                     PGLOBCMA,KGLOBCMA,KCMAARL,KNOCMAR)
!     WHERE:
!           PREPORT  = CMA REPORT
!           KREPORT  = CMA REPORT
!           KSLOT    = TIME SLOT INDEX
!           PGLOBCMA = GLOBAL CMA ARRAY
!           KGLOBCMA = GLOBAL CMA ARRAY
!           KCMAARL  = LEN. OF GLOBAL CMA ARRAY
!           KNOCMAR  = NO. OF OUTPUT CMA REPORTS

!        CMA2CMO IS CALLED BY SCANBUFR

!     METHOD
!     ------

!        AUX. CMA FILE/MEMORY ARRAY IS COPIED TO A FINAL CMA OUTPUT
!     FILE.

!     EXTERNALS
!     ---------

!        IOREQ   - IO FOR OBSERVATIONS
!        RTOI    - REAL TO INTEGER CONVERTION
!        FINCMAA - FINISH AUX. CMA FILE PROCESSING
!        INICMAA - (RE)INITIALISE AUX. CMA FILE PROCESSING
!        GETOCMAR- GET CMA REPORT
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXCRL   ,LOCMAMER
      USE YOMCMHDR , ONLY : NCMRLN
      USE YOMCIOD  , ONLY : CCMAIO   ,CACMAO
      USE YOMIOD   , ONLY : LBUFERIO ,LOCMASIN ,NOUT     ,NCMAIO   ,
     &            NACMAO   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      REAL
     & PREPORT (NMXCRL  )

     & ,PGLOBCMA(NMXGRCML)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXCRL  )

     & ,KGLOBCMA(NMXGICML)

!-----------------------------------------------------------------------

!*
!        1.             BRANCH OFF DEPENDING IF CMA MEMORY/FILE RESIDENT
!                       ------------------------------------------------

      IF(LOCMAMER)                                    GO TO 3
!*
!-----------------------------------------------------------------------

!        2.             FILE RESIDENT CMA: READ IN AUX. CMA AND
!                       ---------------------------------------
!                       AND COPY IT TO OUTPUT CMA FILE
!                       ------------------------------

      IF(.NOT.LBUFERIO)                               GO TO 250

!*          2.0         PRESET

      CLFILEN  = 'CMA'

!*          2.1         REWIND AND CLOSE/REOPEN AUX. CMA FILE

      ILENIN   = NMXCRL
      ILENOUT  = ILENIN
      IUNIT    = NACMAO(KSLOT)
      CLUNIT   = CACMAO(KSLOT)
      IORQTYP  = NIORQTYP(41)
      IFILETYP = NFILETYP( 4)
      ICMAUXU= 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           PREPORT,ILENIN,ILENOUT,ICMAUXU)
      CALL FINCMAA('MAKE CMA',KSLOT)
      CALL INICMAA('MAKE CMA','READ',KSLOT)

!*          2.2         READ IN AUX. CMA FILE

 220  CONTINUE
      IF(.NOT.LBUFERIO)      THEN
        ILENIN = 1
      ELSE
        ILENIN = NMXCRL
      ENDIF
      ILENOUT   = ILENIN
      IUNIT     = NACMAO(KSLOT)
      CLUNIT    = CACMAO(KSLOT)
      IORQTYP   = NIORQTYP(11)
      IFILETYP  = NFILETYP( 4)
      ICMAUXU   = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           PREPORT(NCMRLN  ),ILENIN,ILENOUT,ICMAUXU)
      IF(ICMAUXU.NE.-1)                THEN
        IF(ICMAUXU.NE.0)                 THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2CMO; IO ERROR'')')
          WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMAUXU
          WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
          WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
          CALL ENDRUN
        ELSE
          GO TO 250
        ENDIF
      ENDIF

!*          2.2.1       CONVERT FRST REAL WORD INTO INTEGER

      CALL RTOI(PREPORT(NCMRLN),KREPORT(NCMRLN),1)

!*          2.2.2       IF PB.. FURTHER READ

      IF(.NOT.LBUFERIO)                THEN
        ILENIN   = KREPORT(NCMRLN) - 1
        ILENOUT  = ILENIN
        IUNIT    = NACMAO(KSLOT)
        CLUNIT   = CACMAO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        IFILETYP = NFILETYP( 4)
        ICMAUXU  = 0
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PREPORT(NCMRLN+1),ILENIN,ILENOUT,ICMAUXU)
        IF(ICMAUXU.NE.-1)                THEN
          IF(ICMAUXU.NE.0)                 THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2CMO;'',
     &       '' IO ERROR'')')
            WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMAUXU
            WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
            WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
            CALL ENDRUN
          ELSE
            GO TO 250
          ENDIF
        ENDIF
      ENDIF

!*          2.3         WRITE OUT OUTPUT CMA FILE

      ILENIN   = KREPORT(NCMRLN)
      ILENOUT  = ILENIN
      IUNIT    = NCMAIO(KSLOT)
      CLUNIT   = CCMAIO(KSLOT)
      IORQTYP  = NIORQTYP(21)
      IFILETYP = NFILETYP( 4)
      ICMOU    = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           PREPORT,ILENIN,ILENOUT,ICMOU)
      IF(ICMOU.NE.-1)                THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2CMO'')')
        WRITE(NOUT,'('' IO PROBLEM ON WRITING OUTPUT CMA FILE'')')
        WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMOU
        WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
        WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
        CALL ENDRUN
      ENDIF

!*          2.4         GO FOR NEXT RECORD

      GO TO 220

!*          2.5         EXIT

 250  CONTINUE
      GO TO 4
!*
!-----------------------------------------------------------------------

!        3.             MEMORY RESIDENT CMA
!                       -------------------

 3    CONTINUE

!*          3.0         PRESET

      IUNIT  = NCMAIO(KSLOT)
      CLUNIT = CCMAIO(KSLOT)
      CLFILEN= 'CMA'

!*          3.1         NON-BUFFER IN/OUT CASE

      IF(.NOT.LBUFERIO)      THEN

!*          3.1.1       WRITE OUT A LONG ARRAY

        IF(.NOT.LOCMASIN)            THEN
          ILENIN   = KCMAARL
          ILENOUT  = ILENIN
          IORQTYP  = NIORQTYP(21)
          IFILETYP = NFILETYP( 4)
          ICMOU    = 0
          CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     PGLOBCMA,ILENIN,ILENOUT,ICMOU)
          IF(ICMOU.NE.-1)                THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2CMO'')')
            WRITE(NOUT,'('' IO PROBLEM WHEN WRITING OUTPUT'',
     &       '' CMA FILE'')')
            WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMOU
            WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
            WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
            CALL ENDRUN
          ENDIF

!*          3.1.2       WRITE OUT SINGLE REPORTS

        ELSE

!*          3.1.2.1     PRESET

          LLEND    = .FALSE.
          INEXTCR  = 0
          IGLCMAP  = 0

!*          3.1.2.2     GET CMA REPORT

 3122     CONTINUE
          IREPLEN = NMXCRL
          INEXTCR = INEXTCR + 1
          CALL GETOCMAR(KSLOT   ,
     &     PREPORT ,KREPORT ,IREPLEN,INEXTCR,
     &     PGLOBCMA,KGLOBCMA,KCMAARL,IGLCMAP,KNOCMAR,
     &     LLEND                                     )

!*          3.1.2.3     SEE IF END

          IF(LLEND)                 THEN
            GO TO 4
          ENDIF

!*          3.1.2.4     WRITE IT OUT

          ILENIN   = KREPORT(NCMRLN)
          ILENOUT  = ILENIN
          IORQTYP  = NIORQTYP(21)
          IFILETYP = NFILETYP( 4)
          ICMOU    = 0
          CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     PREPORT,ILENIN,ILENOUT,ICMOU)
          IF(ICMOU.NE.-1)                THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2CMO'')')
            WRITE(NOUT,'('' IO PROBLEM ON WRITING OUTPUT'',
     &       '' CMA FILE'')')
            WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMOU
            WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
            WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
            CALL ENDRUN
          ENDIF

!*          3.1.2.5     GO FOR NEXT REPORT

          GO TO 3122
        ENDIF

!*          3.2         BUFFER IN/OUT CASE

      ELSE

!*          3.2.1       PRESET

        LLEND    = .FALSE.
        INEXTCR  = 0
        IGLCMAP  = 0

!*          3.2.2       GET CMA REPORT

 322    CONTINUE
        IREPLEN = NMXCRL
        INEXTCR = INEXTCR + 1
        CALL GETOCMAR(KSLOT   ,
     &   PREPORT ,KREPORT ,IREPLEN,INEXTCR,
     &   PGLOBCMA,KGLOBCMA,KCMAARL,IGLCMAP,KNOCMAR,
     &   LLEND                             )

!*          3.2.3       SEE IF END

        IF(LLEND)                 THEN
          GO TO 4
        ENDIF

!*          3.2.4       WRITE IT OUT

        ILENIN   = KREPORT(NCMRLN)
        ILENOUT  = ILENIN
        IORQTYP  = NIORQTYP(21)
        IFILETYP = NFILETYP( 4)
        ICMOU    = 0
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PREPORT,ILENIN,ILENOUT,ICMOU)
        IF(ICMOU.NE.-1)                THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMA2CMO'')')
          WRITE(NOUT,'('' IO PROBLEM ON WRITING OUTPUT CMA FILE'')')
          WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMOU
          WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
          WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
          CALL ENDRUN
        ENDIF

!*          3.2.5       GO FOR NEXT REPORT

        GO TO 322
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

 4    CONTINUE
      RETURN
      END SUBROUTINE CMA2CMO
