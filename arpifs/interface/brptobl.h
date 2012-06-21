SUBROUTINE BRPTOBL(KLEN,PPSP)

!***** *brptob*  ****  BRoadcast Pressure TO Bset of processors, 
!                    after Legendre transforms for Fourier space
!                   horizontal diffusion

!     Purpose.
!     --------
!               for the Horizontal Diffusion computations, the 
!               pressure at ground level is used in all processors.
!               However, after Legendre transforms only the  processor
!               with NPSP.eq.1 has this 2D field in its memory.
!               We then
!               need to broadcast the pressure field coefficients to
!               all processors within a B-set. (and NPRTRV broadcasts
!               occur simultaneously)


!**   Interface.
!     ----------
!        *call* *brptobl

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  - communication interface

!     Reference.
!     ----------


!     Author.
!     -------
!        M.Tolstykh after BRPTOB,
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-23 
!        M.Hamrud   : 00-02-02  Removal of MYSENDV etc.
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,NPSP, MYSETW
USE YOMTAG   , ONLY : MTAGLM
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY ARGUMENTS
INTEGER_M,INTENT(IN) :: KLEN
REAL_B,INTENT(INOUT) :: PPSP (KLEN)

END SUBROUTINE BRPTOBL
