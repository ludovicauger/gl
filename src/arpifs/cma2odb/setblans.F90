SUBROUTINE SETBLANS(KOUT)

!**** SUBROUTINE SETBLANS - DEFINE EXPECTED EXPANDED BUFR FORMAT FOR
!                           LAND SURFACE OBSERVATION TYPES AS WELL AS A
!                           NUMBER OF LOOKUP TABLES

!        D. VASILJEVIC     ECMWF     01/07/94

!     PURPOSE
!     -------

!        DEFINE THE EXPECTED EXPANDED BUFR FORMAT FOR LAND SURFACE
!     OBSERVATION TYPES AS WELL AS A NUMBER OF LOOKUP TABLES

!**   INTERFACE
!     ---------


!        CALL SETBLANS(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETBLANS IS CALLED BY SETBUFRD

!     METHOD
!     ------

!        EXPECTED EXPANDED BUFR FORMAT IS STORE IN ARRAYS CBNAMES,
!     CBUNITS AND NBDESCR.

!     EXTERNALS
!     ---------

!        SETBLSNO - DEFINE LAND SURFACE (NORMAL)
!        SETBLSHI - DEFINE LAND SURFACE (HIGH)

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------

!*

!        6.             DEFINE EXPANDED BUFR FORMAT FOR LAND SURFACE
!                       -------------------------------------------


!*          6.1         LAND SURFACE (NORMAL)


USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KOUT

#include "setblshi.intfb.h"
#include "setblsno.intfb.h"

CALL SETBLSNO(KOUT)

!*          6.4         LAND SURFACE (HIGH)

CALL SETBLSHI(KOUT)
!*
!-----------------------------------------------------------------------

!        11.            RETURN
!                       ------

RETURN
END SUBROUTINE SETBLANS



