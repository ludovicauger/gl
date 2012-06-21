      SUBROUTINE IOREWIND(KFILETYP,KUNIT,CDUNIT)

!**** SUBROUTINE IOREWIND - HAT ROUTINE FOR IO REWIND

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        IO HAT ROUTINE

!**   INTERFACE
!     ---------

!        CALL IOREWIND(KFILETYP,KUNIT,CDUNIT)
!     WHERE:
!           KFILETYP = FILE TYPE
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME

!        IOREWIND IS CALLED BY

!**   METHOD
!     ------

!        AN APPROPIRIATE IO REWIND ACTION IS TAKEN.

!**   EXTERNALS
!     ---------

!        ENDRUN - ABORT
!        PBSEEK - REPOSITION FILE

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NFILETYP,
     &                      lnewcmaio, lnewbufrio

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT
!*
!-----------------------------------------------------------------------

!        1.       REWIND FILE
!                 -----------


!*          1.1   NAMELIST FILE; THERE ARE NO RETURN CODES

      IF(KFILETYP.EQ.NFILETYP( 1))            THEN
        REWIND KUNIT

!*          1.2   ORDINARY FILE; THERE ARE NO RETURN CODES:

      ELSEIF(KFILETYP.EQ.NFILETYP( 2))       THEN 
        REWIND KUNIT

!*          1.3   BUFR FILE

      ELSEIF(KFILETYP.EQ.NFILETYP( 3))       THEN 

!*          1.3.1 BUFFER IN/OUT CASE; THERE ARE NO RETURN CODES:

        IF(LBUFERIO)                  THEN
          REWIND KUNIT

!*          1.3.2 REWIND FILE (USING PBSEEK)
!                 RETURN CODES:
!                 1. >= 0 = BYTES OFFSET FROM THE START OF FILE
!                 2.   -1 = EOF
!                 3.   -2 = ERROR IN HANDLING THE FILE

        ELSE
          IRET = 0
          CALL PBSEEK(KUNIT,0,0,IRET)
          IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREWIND'')')  
            WRITE(NOUT,'('' COULD NOT REPOSITION THE FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ENDIF
        ENDIF

!*          1.4   CMA FILE

      ELSEIF(KFILETYP.EQ.NFILETYP( 4))       THEN 

!*          1.4.1 BUFFER IN/OUT CASE; THERE ARE NO RETURN CODES:

        IF(LBUFERIO)                  THEN
          REWIND KUNIT

!*          1.4.2 REWIND FILE (USING PBSEEK)
!                 RETURN CODES:
!                 1. >= 0 = BYTES OFFSET FROM THE START OF FILE
!                 2.   -1 = EOF
!                 3.   -2 = ERROR IN HANDLING THE FILE

        ELSE
          IRET = 0
          if (lnewcmaio) then
             CALL cma_rewind(KUNIT,IRET)
          else
             CALL PBSEEK(KUNIT,0,0,IRET)
          endif
          IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREWIND'')')  
            WRITE(NOUT,'('' COULD NOT REPOSITION THE FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ENDIF
        ENDIF

!*          1.5   UNKNOWN FILE TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREWIND'')')  
        WRITE(NOUT,'('' FILE TYPE NOT KNOWN:'',I10)') KFILETYP
        CALL ENDRUN
      ENDIF

!*          1.6   FILE REPOSITIONED

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE IOREWIND
