      SUBROUTINE SULEVLAY

!**** SUBROUTINE SULEVLAY - SETUP LEVEL/LAYER PARAMETERS/ARRAYS

!        D. VASILJEVIC    ECMWF   06/09/1994

!**   PURPOSE
!     -------

!        SETUP LEVEL/LAYER STRUCTURES

!**   INTERFACE
!     ---------

!        CALL SULEVLAY

!        SULEVLAY IS CALLED BY MAKECMA

!**   METHOD
!     ------

!        NECESSARY PARAMETERS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------


!**   MODIFICTIONS
!     ------------

!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LFEEDBAC
      USE YOMLVLY  , ONLY : LOBTHLAY ,LOBPWLAY ,NMXSTLV  ,NOTHLAY  ,
     &            NOPWLAY  ,STPRELV  ,STPRELVL ,TTHLAY   ,BTHLAY   ,
     &            TPWLAY   ,BPWLAY
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!        1.       STANDARD PRESSURE LEVELS AND THEIR LNS.
!                 ---------------------------------------


!*          1.1   STANDARD PRESSURE LEVELS IN Pa

      STPRELV( 1) = 100000.
      STPRELV( 2) =  85000.
      STPRELV( 3) =  70000.
      STPRELV( 4) =  50000.
      STPRELV( 5) =  40000.
      STPRELV( 6) =  30000.
      STPRELV( 7) =  25000.
      STPRELV( 8) =  20000.
      STPRELV( 9) =  15000.
      STPRELV(10) =  10000.
      STPRELV(11) =   7000.
      STPRELV(12) =   5000.
      STPRELV(13) =   3000.
      STPRELV(14) =   2000.
      STPRELV(15) =   1000.

!*          1.2   LN OF STANDARD PRESSURE LEVELS

      DO JLN = 1 , NMXSTLV
        STPRELVL(JLN) = LOG(STPRELV(JLN))
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.       LAYERS
!                 ------


!*          2.0   OBSERVED/PREDEFINED LAYERS SWITCH

      LOBTHLAY = .TRUE.
      LOBPWLAY = .TRUE.

!*          2.1   NO. OF LAYERS

      IF(.NOT.LFEEDBAC)   THEN
        NOTHLAY  = 15
      ENDIF
      NOPWLAY  =  3

!*          2.2   STANDARD PRESSURE LAYERS


!*          2.2.1 THICKNESS

      BTHLAY( 1) = 100000.
      TTHLAY( 1) =  85000.

      BTHLAY( 2) =  85000.
      TTHLAY( 2) =  70000.

      BTHLAY( 3) =  70000.
      TTHLAY( 3) =  50000.

      BTHLAY( 4) =  50000.
      TTHLAY( 4) =  40000.

      BTHLAY( 5) =  40000.
      TTHLAY( 5) =  30000.

      BTHLAY( 6) =  30000.
      TTHLAY( 6) =  25000.

      BTHLAY( 7) =  25000.
      TTHLAY( 7) =  20000.

      BTHLAY( 8) =  20000.
      TTHLAY( 8) =  15000.

      BTHLAY( 9) =  15000.
      TTHLAY( 9) =  10000.

      BTHLAY(10) =  10000.
      TTHLAY(10) =   7000.

      BTHLAY(11) =   7000.
      TTHLAY(11) =   5000.

      BTHLAY(12) =   5000.
      TTHLAY(12) =   3000.

      BTHLAY(13) =   3000.
      TTHLAY(13) =   2000.

      BTHLAY(14) =   2000.
      TTHLAY(14) =   1000.

!*          2.2.2 PWC

      BPWLAY( 1) = 100000.
      TPWLAY( 1) =  85000.

      BPWLAY( 2) =  85000.
      TPWLAY( 2) =  70000.

      BPWLAY( 3) =  70000.
      TPWLAY( 3) =  50000.

      BPWLAY( 4) =  50000.
      TPWLAY( 4) =  40000.

      BPWLAY( 5) =  40000.
      TPWLAY( 5) =  30000.

      BPWLAY( 6) =  30000.
      TPWLAY( 6) =  25000.

      BPWLAY( 7) =  25000.
      TPWLAY( 7) =  20000.

      BPWLAY( 8) =  20000.
      TPWLAY( 8) =  15000.

      BPWLAY( 9) =  15000.
      TPWLAY( 9) =  10000.

      BPWLAY(10) =  10000.
      TPWLAY(10) =   7000.

      BPWLAY(11) =   7000.
      TPWLAY(11) =   5000.

      BPWLAY(12) =   5000.
      TPWLAY(12) =   3000.

      BPWLAY(13) =   3000.
      TPWLAY(13) =   2000.

      BPWLAY(14) =   2000.
      TPWLAY(14) =   1000.
!*
!-----------------------------------------------------------------------

!        3.       OVERWRITE SOME VALUES
!                 ---------------------

      IF(.NOT.LFEEDBAC)   THEN
        CALL READNL('NAMLVLY')
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.       SETUP DONE
!                 ----------

      WRITE(NOUT,'(''0LEVEL/LAYER STRUCTURE SETUP'')')
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SULEVLAY
