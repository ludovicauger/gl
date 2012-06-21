      SUBROUTINE INIOSIMF(CDRUN,
     &                    KSLOT,
     &                    PREPORT,KREPORT,
     &                    PIGLOSIM,KIGLOSIM,KIGLSIMP,KNOISIMM)

!**** SUBROUTINE INIOSIMF - INITIALISE OF OUTPUT SIM. OBS. FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        OUTPUT SIM. OBS. FILE(S) INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INIOSIMF(CDRUN,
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

!        INIOSIMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE SIM. OBS. FILE IS OPENED AND DDR CREATED

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!-----------------------------------------------------------------------


      USE YOMSIM   , ONLY : NMXGISML ,NMXGRSML ,NMXSRL
      USE YOMSIMF  , ONLY : NSIDDRL
      USE YOMGLP   , ONLY : NANDAT   ,NANTIM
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


!        1.             OUTPUT SIM. OBS. FILE
!                       ---------------------

      WRITE(NOUT,'(''0SUBROUTINE INIOSIMF'')')
      WRITE(NOUT,'('' OUTPUT SIM. OBS. FILE INITIALISATION'')')

!*          1.1         OPEN OUTPUT SIM. OBS. UNIT

      IAUNIT   = 0
      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NSIMUIO(KSLOT)
      CLUNIT   = CSIMUIO(KSLOT)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)
      IORQTYP  = NIORQTYP( 6)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IAUNIT)
      NSIMUIO(KSLOT) = IUNIT

!*          1.2         STORE DDR

      ZREC(1)  = NANDAT
      ZREC(2)  = NANTIM

!*          1.2.1       WRITE IT

      IUNIT    = NSIMUIO(KSLOT)
      CLUNIT   = CSIMUIO(KSLOT)
      IUNITS   = 0
      IORQTYP  = NIORQTYP(21)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 6)
      ILENIN   = NSIDDRL
      ILENOUT  = ILENIN
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &           ZREC   ,ILENIN  ,ILENOUT,IUNITS        )
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIOSIMF

