      SUBROUTINE INICMAIO(CDRUN,KSLOT,
     &                    PCMDDR1,KCMDDR1,PCMDDR2,KCMDDR2,KDDRLEN,
     &                    PREPORT,KREPORT,PGLOCMA,KGLOCMA,
     &                    KGLCMAP,KNOCMAR)

!**** SUBROUTINE INICMAIO - INITIALISE INPUT/OUTPUT CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        OUTPUT CMA FILE(S) INITIIALISATION

!**   INTERFACE
!     ---------

!        CALL INICMAIO(CDRUN,
!                      KSLOT,
!                      PCMDDR1,KCMDDR1,PCMDDR2,KCMDDR2,KDDRLEN,
!                      PREPORT,KREPORT,PGLOCMA,KGLOCMA,
!                      KGLCMAP,KNOCMAR)
!     WHERE:
!           CDRUN    = RUN TYPE
!           KSLOT    = TIME SLOT INDEX  
!           PCMDDR1  = CMA DDR1
!           KCMDDR1  = CMA DDR1
!           PCMDDR2  = CMA DDR2
!           KCMDDR2  = CMA DDR2
!           KDDRLEN  = DDR LEN.
!           PREPORT  = CMA REPORT
!           KREPORT  = CMA REPORT
!           PGLOCMA  = GLOBAL CMA ARRAY
!           KGLOCMA  = GLOBAL CMA ARRAY
!           KGLCMAP  = CURRENT GLOBAL CMA ARRAY POINTER
!           KNOCMAR  = NO. OF CMA REPORTS


!        INICMAIO IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE CMA FILE IS TESTED TO SEE IF FILE IS
!     PRESENT. IF SO, CMA DDRS ARE PROCESSED.

!     EXTERNALS
!     ---------

!        IOREQ    - IO
!        CMALOAD  - LOAD CMA REPORTS INTO MEMORY
!        FINCMAIO - FINISH CMA FILE PROCESSING
!        ENDRUN   - ABORT

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXCRL   ,LICMAMER
      USE YOMCIOD  , ONLY : CLUNIT   ,CCMAIO
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NCMAIO   ,NIORQTYP ,
     &            NFILETYP

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & PCMDDR1 (KDDRLEN)   ,   PCMDDR2(KDDRLEN)

     & ,PREPORT (NMXCRL )   ,   PGLOCMA(NMXGRCML)

!-----------------------------------------------------------------------

      INTEGER
     & KCMDDR1 (KDDRLEN)   ,   KCMDDR2(KDDRLEN)

     & ,KREPORT (NMXCRL )   ,   KGLOCMA(NMXGICML)
!-----------------------------------------------------------------------

!        1.             CMA FILE
!                       --------

      WRITE(NOUT,'(''0SUBROUTINE INICMAIO'')')
      WRITE(NOUT,'('' CMA FILE INITIALISATION'')')

!*          1.1         CMA FILE STATUS VARIABLES

      IAUNIT= 0
      IOUNIT= 0

!*          1.2         MAKE CMA RUN

      IF(CDRUN.EQ.'MAKE CMA')                THEN

!*          1.2.1       OPEN OUTPUT CMA UNIT

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP( 5)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        IF(LBUFERIO)     THEN
          IORQTYP  = NIORQTYP( 4)
        ELSE
          IORQTYP  = NIORQTYP( 2)
        ENDIF
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        NCMAIO(KSLOT) = IUNIT

!*          1.3         TOOLS RUN

      ELSEIF(CDRUN.EQ.'TOOLS')               THEN

!*          1.3.1       OPEN INPUT CMA UNIT

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP( 5)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        IF(LBUFERIO)     THEN
          IORQTYP  = NIORQTYP( 3)
        ELSE
          IORQTYP  = NIORQTYP( 1)
        ENDIF
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        NCMAIO(KSLOT) = IUNIT

!*          1.3.2       READ FIRST DDR

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        IF(IOUNIT.NE.-1)           THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
          WRITE(NOUT,'('' ERROR READING FIRST CMA DDR'')')
          WRITE(NOUT,'('' IOUNIT='',I5)') IOUNIT
          CALL ENDRUN
        ENDIF

!*          1.3.3       READ SECOND DDR

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR2,ILENIN,ILENOUT,IOUNIT)
        IF(IOUNIT.NE.-1)           THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
          WRITE(NOUT,'('' ERROR READING SECOND CMA DDR'')')
          WRITE(NOUT,'('' IOUNIT='',I5)') IOUNIT
          CALL ENDRUN
        ENDIF

!*          1.3.4       LOAD CMA REPORTS

        IF(LICMAMER)             THEN
          IUNIT    = NCMAIO(KSLOT)
          CLUNIT   = CCMAIO(KSLOT)
          CALL CMALOAD(IUNIT  ,CLUNIT ,
     &     PREPORT,KREPORT,
     &     PGLOCMA,KGLOCMA,KGLCMAP,KNOCMAR)
        ENDIF

!*          1.4         GET INITIAL DDR INFO.

      ELSEIF(CDRUN.EQ.'GET IINF')               THEN

!*          1.4.1       OPEN OUTPUT CMA UNIT

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP( 5)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        IF(LBUFERIO)     THEN
          IORQTYP  = NIORQTYP( 3)
        ELSE
          IORQTYP  = NIORQTYP( 1)
        ENDIF
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        NCMAIO(KSLOT) = IUNIT

!*          1.4.2       READ FIRST DDR

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        IF(IOUNIT.NE.-1)           THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
          WRITE(NOUT,'('' ERROR READING FIRST CMA DDR'')')
          WRITE(NOUT,'('' IOUNIT='',I5)') IOUNIT
          CALL ENDRUN
        ENDIF

!*          1.4.3       READ SECOND DDR

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR2,ILENIN,ILENOUT,IOUNIT)
        IF(IOUNIT.NE.-1)           THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
          WRITE(NOUT,'('' ERROR READING SECOND CMA DDR'')')
          WRITE(NOUT,'('' IOUNIT='',I5)') IOUNIT
          CALL ENDRUN
        ENDIF

!*          1.4.4       REWIND/CLOSE FILE

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(41)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        CALL FINCMAIO(CDRUN,KSLOT)

!*          1.5         OLD CMA/BUFR FEEDBACK RUN

      ELSEIF(CDRUN.EQ.'BUFDBACK'.OR.
     &        CDRUN.EQ.'CMFDBACK'    )           THEN

!*          1.5.1       OPEN INPUT CMA UNIT

        IOUNIT = 0
        ILENIN = KDDRLEN
        ILENOUT= ILENIN
        IUNIT  = NCMAIO(KSLOT)
        CLUNIT = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP( 5)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        IF(LBUFERIO)     THEN
          IORQTYP  = NIORQTYP( 3)
        ELSE
          IORQTYP  = NIORQTYP( 1)
        ENDIF
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        NCMAIO(KSLOT) = IUNIT

!*          1.5.2       READ FIRST DDR

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR1,ILENIN,ILENOUT,IOUNIT)
        IF(IOUNIT.NE.-1)           THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
          WRITE(NOUT,'('' ERROR READING FIRST CMA DDR'')')
          WRITE(NOUT,'('' IOUNIT='',I5)') IOUNIT
          CALL ENDRUN
        ENDIF

!*          1.5.3       READ SECOND DDR

        IOUNIT   = 0
        ILENIN   = KDDRLEN
        ILENOUT  = ILENIN
        IUNIT    = NCMAIO(KSLOT)
        CLUNIT   = CCMAIO(KSLOT)
        IORQTYP  = NIORQTYP(11)
        CLFILEN  = 'CMA'
        IFILETYP = NFILETYP( 4)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   PCMDDR2,ILENIN,ILENOUT,IOUNIT)
        IF(IOUNIT.NE.-1)           THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
          WRITE(NOUT,'('' ERROR READING SECOND CMA DDR'')')
          WRITE(NOUT,'('' IOUNIT='',I5)') IOUNIT
          CALL ENDRUN
        ENDIF

!*          1.5.4       LOAD CMA REPORTS

        IF(LICMAMER)             THEN
          IUNIT    = NCMAIO(KSLOT)
          CLUNIT   = CCMAIO(KSLOT)
          CALL CMALOAD(IUNIT  ,CLUNIT ,
     &     PREPORT,KREPORT,
     &     PGLOCMA,KGLOCMA,KGLCMAP,KNOCMAR)
        ENDIF

!*          1.6         RUN NOT KNOWN

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE INICMAIO'')')
        WRITE(NOUT,'('' NOT KNOWN RUN'')')
        WRITE(NOUT,'('' CDRUN='',A)') CDRUN
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INICMAIO
