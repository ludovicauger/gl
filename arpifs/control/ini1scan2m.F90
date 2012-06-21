SUBROUTINE INI1SCAN2M(CDCONF,KCONF,LDDERR,LD2D,LDVFP,LDHFP,LDJGNR)
!****-------------------------------------------------------------------
!**** *INI1SCAN2M* - Identify what to do in the present call to SCAN2M*
!****-------------------------------------------------------------------
!     Purpose.   
!     --------
!**   Interface.
!     ----------
!        *CALL* *INI1SCAN2M (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KCONF  - model configuration
!                              LDDERR -
!                              LD2D -
!                              LDVFP -
!                              LDHFP -
!                              LDJGNR -

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original - 97-05-05
!        R. El Khatib 00-07-31 Reorganize fullpos conf(5:5)


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCONF

!     DUMMY LOGICAL SCALARS
LOGICAL LD2D
LOGICAL LDDERR
LOGICAL LDHFP
LOGICAL LDJGNR
LOGICAL LDVFP



CHARACTER*9 CDCONF
!     ------------------------------------------------------------------

!*       1.1 INITIAL SETUP



LDDERR = CDCONF(3:3) /= 'B' .AND. CDCONF(3:3) /= 'D' .AND.&
         &CDCONF(3:3) /= 'P' .AND. CDCONF(3:3) /= '1'

LD2D = KCONF/100 == 2.OR. KCONF/10 == 12.OR.&
       &KCONF/10  == 32.OR. KCONF/10 == 42.OR.&
       &KCONF/10  == 52.OR. KCONF/10 == 62.OR.&
       &KCONF/10  == 82

LDVFP =  (CDCONF(5:5) == 'B').OR.(CDCONF(5:5) == 'H')&
     &.OR.(CDCONF(5:5) == 'V').OR.(CDCONF(5:5) == 'T')&
     &.OR.(CDCONF(5:5) == 'S').OR.(CDCONF(5:5) == 'M')&
     &.OR.(CDCONF(5:5) == 'Z').OR.(CDCONF(5:5) == 'E')

LDHFP =  (CDCONF(5:5) == 'A').OR.(CDCONF(5:5) == 'I').OR.(CDCONF(5:5) == 'G')&
    &.OR.(CDCONF(5:5) == 'P').OR.(CDCONF(5:5) == 'C').OR.(CDCONF(5:5) == 'X')

LDJGNR = CDCONF(6:6) == 'A' .OR. CDCONF(6:6) == 'B' .OR.&
         &CDCONF(6:6) == 'G' .OR. CDCONF(6:6) == 'H' .OR.&
         &CDCONF(6:6) == 'M' .OR. CDCONF(6:6) == 'N' .OR.&
         &CDCONF(6:6) == 'P' .OR. CDCONF(6:6) == 'Q' .OR.&
         &CDCONF(6:6) == 'R' .OR. CDCONF(6:6) == 'S' .OR.&
         &CDCONF(6:6) == 'W' .OR. CDCONF(6:6) == 'X' .OR.&
         &CDCONF(6:6) == 'Y' .OR. CDCONF(6:6) == 'Z'

RETURN
END SUBROUTINE INI1SCAN2M



