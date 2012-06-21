SUBROUTINE SUCMAF(LDINCREM,LDCANARI,KMDI)

!**** SUBROUTINE SUCMAF - CENTRAL MEMORY ARRAY/ODB FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET CMA FORMAT

!**   INTERFACE
!     ---------

!        CALL SUCMAF(LDINCREM,LDCANARI,KMDI)
!     WHERE:
!           LDINCREM = INCREMENTAL SWITCH
!           LDCANARI = CANARI NFRENCH OI) SWITCH
!           KMDI     = MISSING IND.

!        SUCMAF IS CALLED BY

!**   METHOD
!     ------

!        CMA/ODB FORMAT IS SET.

!**   EXTERNALS
!     ---------

!       SUCMAD1  - FIRST DDR FORMAT
!       SUCMAD2  - SECOND DDR FORMAT
!       SUCMAHF  - FIXED HEADER PART FORMAT
!       SUCMAHO  - OPTIONAL HEADER PART FORMAT
!       SUCMABDF - FIXED BODY ENTRY PART FORMAT
!       SUCMABRD - OPTIONAL (RUN DEPENDENT) BODY ENTRY FORMAT
!       SUCMABTD - OPTIONAL (OBS./CODE TYPE DEPENDENT) BODY ENTRY FORMAT

!**   MODIFICATION
!     ------------

!-----------------------------------------------------------------------




#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KMDI

!     DUMMY LOGICAL SCALARS
LOGICAL LDCANARI
LOGICAL LDINCREM

!        1.       CMA/ODB DDR FORMAT
!                 ------------------


!*          1.1   FIRST CMA/ODB DDR


CALL SUCMAD1

!*          1.2   SECOND CMA/ODB DDR

CALL SUCMAD2

!*
!-----------------------------------------------------------------------

!        2.        CMA HEADER FORMAT
!                  -----------------


!*          2.1    FIXED PART

!CALL SUCMAHF
CALL SUCMAHFP

!*          2.2    OPTIONAL (OBS./CODE TYPE DEPENDENT)

!CALL SUCMAHO(LDINCREM,LDCANARI,KMDI)
CALL SUCMAHOP(KMDI)
!*
!-----------------------------------------------------------------------

!        3.        CMA BODY ENTRY FORMAT
!                  ---------------------


!*          3.1    FIXED PART

!CALL SUCMABDF
CALL SUCMBDFP

!*          3.2    OPTIONAL PART (RUN DEPENDENT)

!CALL SUCMABRD(LDINCREM,LDCANARI)

!*          3.3    OPTIONAL PART (OBS./CODE TYPE DEPENDENT)

!CALL SUCMABTD
CALL SUCMBDTP
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

RETURN
END SUBROUTINE SUCMAF
