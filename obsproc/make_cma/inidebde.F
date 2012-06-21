      SUBROUTINE INIDEBDE(CDRUN,CDFOTYP)

!**** SUBROUTINE INIDEBDE - INITIALISE BUFR DECODING DEBUG FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FILE INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INIDEBDE(CDRUN,CDFOTYP)
!     WHERE:
!           CDRUN   = RUN TYPE
!           CDFOTYP = FILE OPERATION TYPE  

!        INIDEBDE IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS OPENED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CBUGDE
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NBUGDE   ,NIORQTYP ,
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

      WRITE(NOUT,'(''0SUBROUTINE INIDEBDE'')')
      WRITE(NOUT,'('' BUFR DECODING DEBUG FILE INITIALISATION'')')

!*          1.1         OPEN UP FILE

      ILENIN = 1
      ILENOUT= ILENIN
      IUNIT  = NBUGDE
      CLUNIT = CBUGDE
      IUNITS = 0
      IORQTYP  = NIORQTYP( 5)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      IF(CDFOTYP.EQ.'READ')        THEN
        IF(LBUFERIO)                 THEN
          IORQTYP  = NIORQTYP( 3)
        ELSE
          IORQTYP  = NIORQTYP( 1)
        ENDIF
      ELSE
        IF(LBUFERIO)                 THEN
          IORQTYP  = NIORQTYP( 4)
        ELSE
          IORQTYP  = NIORQTYP( 2)
        ENDIF
      ENDIF
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
      NBUGDE = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIDEBDE

