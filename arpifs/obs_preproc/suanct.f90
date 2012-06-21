SUBROUTINE SUANCT

!**** SUBROUTINE SUANCT - ANALYSIS NUMERICAL CONSTANTS

!        D. VASILJEVIC    ECMWF   06/03/1990

!     PURPOSE
!     -------

!        SET NUMERICAL CONSTANTS

!**   INTERFACE
!     ---------

!        SUANCT IS CALLED BY SUBROUTINE SUOBS

!     METHOD
!     ------

!        NECESSARY NUMERICAL CONSTANTS ARE KEPT IN COMMON/YOMANCS/.

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMANCS  , ONLY : NMDI     ,NOBITS   ,RMDI     ,RADIANS  ,&
            &RDEGREES ,EPSMAC   ,RSQRT2PI
USE YOMCST   , ONLY : RPI

IMPLICIT NONE

!     LOCAL REAL SCALARS
REAL_B :: Z



!*          1.1   SOME COMMON DATA IS INITIALIZED IN BLOCK DATA SUANCTBL

!*          1.3   RAD./DEG. CONVERTIONS

RADIANS =RPI/180._JPRB
RDEGREES=180._JPRB/RPI

!*          1.4   MACHINE PRECISION

EPSMAC  = EPSILON(Z)

!*          1.6   NO. OF BITS IN A INTEGER USED

NOBITS  = 32
!*          1.7   SQRT(2*PI) USED IN VARIATIONAL QC

RSQRT2PI=SQRT(_TWO_*RPI)
!DP
!DP
!DP
NMDI   =2147483647
RMDI   =-NMDI
!DP
!DP

!     ------------------------------------------------------------------

!*       2.       RETURN
!                 ------

RETURN
END SUBROUTINE SUANCT
