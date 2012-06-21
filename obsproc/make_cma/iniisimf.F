      SUBROUTINE INIISIMF(CDRUN,
     &                    KSLOT,
     &                    PREPORT,KREPORT,
     &                    PIGLOSIM,KIGLOSIM,KIGLSIMP,KNOISIMM)

!**** SUBROUTINE INIISIMF - INITIALISE OF INPUT SIM. OBS. FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        INPUT SIM. OBS. FILE(S) INITIIALISATION

!**   INTERFACE
!     ---------

!        CALL INIISIMF(CDRUN,
!                      KSLOT,
!                      PREPORT,KREPORT,
!                      PIGLOSIM,KIGLOSIM,KIGLSIMP,KNOISIMM)
!     WHERE:
!           CDRUN    = RUN TYPE
!           KSLOT    = TIME SLOT INDEX
!           PREPORT  =
!           KREPORT  =
!           PIGLOSIM =
!           KIGLOSIM =
!           KIGLSIMP =
!           KNOISIMM =

!        INIISIMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE SIM. OBS. FILE IS OPENED AND DDR READ.

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!-----------------------------------------------------------------------


      USE YOMSIM   , ONLY : LISIMMER ,NMXGISML ,NMXGRSML ,NMXSRL
      USE YOMSIMF  , ONLY : NSIDDRL  ,NSIDATE  ,NSITIME
      USE YOMGLP   , ONLY : NANDAT   ,NANTIM   ,NO6HTSL
      USE YOMNUMC  , ONLY : NDAYFINH
      USE YOMCIOD  , ONLY : CSIMUIO
      USE YOMIOD   , ONLY : NOUT     ,NSIMUIO  ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & ZREC   (       2)

     & ,PREPORT(NMXSRL  ) , PIGLOSIM(NMXGRSML)

!-----------------------------------------------------------------------

      INTEGER
     & IREC   (       2)

     & ,KREPORT(NMXSRL  ) , KIGLOSIM(NMXGISML)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (IREC(1),ZREC(1))

!-----------------------------------------------------------------------


!        1.             INPUT SIM. OBS. FILE
!                       --------------------

      WRITE(NOUT,'(''0SUBROUTINE INIISIM'')')
      WRITE(NOUT,'('' INPUT SIM. OBS. FILE INITIALISATION'')')

!*          1.1         OPEN SIM. OBS. UNIT

      IAUNIT   = 0
      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NSIMUIO(KSLOT)
      CLUNIT   = CSIMUIO(KSLOT)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)
      IORQTYP  = NIORQTYP( 5)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IAUNIT)
      NSIMUIO(KSLOT) = IUNIT

!*          1.2         GET DDR


!*          1.2.1       READ IT

      IUNIT    = NSIMUIO(KSLOT)
      CLUNIT   = CSIMUIO(KSLOT)
      IUNITS   = 0
      IORQTYP  = NIORQTYP(11)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 6)
      ILENIN   = NSIDDRL
      ILENOUT  = ILENIN
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &           ZREC   ,ILENIN  ,ILENOUT,IUNITS        )

!*          1.2.2       CHECK DATE/TIME

      IFREQ  = NDAYFINH
      IDTANA = MOD(NANDAT,1000000)
      ITMANA = NANTIM
      IDATE  = NINT(ZREC(NSIDATE))
      IDTCO  = MOD(IDATE ,1000000)
      ITIME  = NINT(ZREC(NSITIME))
      IF(CDRUN.EQ.'TOOLS')          THEN
        NANDAT = IDATE
        NANTIM = ITIME
        GO TO 130
      ENDIF  
      DO JTIM = 0 , NO6HTSL*IFREQ , IFREQ
        ITMANA = NANTIM + JTIM*10000
        CALL MODDTTM(IDTANA,ITMANA)
        IF(IDTCO.EQ.IDTANA.AND.ITIME.EQ.ITMANA    )   THEN
          CALL RESETDT(IDTANA,ITMANA)
          GO TO 130
        ENDIF
      ENDDO
      WRITE(NOUT,'('' INVALID SIM. OBS. DATE/TIME'')')
      WRITE(NOUT,'('' DATE   = '',I10)') IDATE
      WRITE(NOUT,'('' TIME   = '',I10)') ITIME
      CALL ENDRUN

!*          1.3         LOAD INTO MEMORY

 130  CONTINUE
      IF(LISIMMER)             THEN
        CALL SIMLOAD(IUNIT  ,CLUNIT ,
     &   PREPORT,KREPORT,
     &   PIGLOSIM,KIGLOSIM,KIGLSIMP,KNOISIMM)
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIISIMF

