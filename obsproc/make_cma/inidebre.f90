      SUBROUTINE INIDEBRE(CDRUN,CDFOTYP)

!**** SUBROUTINE INIDEBRE - INITIALISE BUFR (RANGE) DECODING DEBUG FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FILE INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INIDEBRE(CDRUN,CDFOTYP)
!     WHERE:
!           CDRUN   = RUN TYPE
!           CDFOTYP = FILE OPERATION TYPE

!        INIDEBRE IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS OPENED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CBUGRE
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NBUGRE   ,NIORQTYP ,
     &            NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN,CDFOTYP

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)
!*
!-----------------------------------------------------------------------

!        1.             BUFR DECODING DEBUG FILE INITIALISATION
!                       ---------------------------------------

      WRITE(NOUT,'(''0SUBROUTINE INIDEBRE'')')
      WRITE(NOUT,'('' BUFR DECODING DEBUG FILE (FOR RANGE)'',
     &             '' INITIALISATION'')')

!*          1.1         OPEN UP FILE

      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NBUGRE
      CLUNIT   = CBUGRE
      IUNITS   = 0
      IORQTYP  = NIORQTYP( 3)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      IF(CDFOTYP.EQ.'READ')           THEN
        IF(LBUFERIO)                    THEN
          IORQTYP  = NIORQTYP( 3)
        ELSE
          IORQTYP  = NIORQTYP( 1)
        ENDIF
      ELSE
        IF(LBUFERIO)                    THEN
          IORQTYP  = NIORQTYP( 4)
        ELSE
          IORQTYP  = NIORQTYP( 2)
        ENDIF
      ENDIF
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
      NBUGRE = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIDEBRE
