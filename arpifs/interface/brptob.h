SUBROUTINE BRPTOB(PPSP,PSPT,PSPTALLG,LTEMP)

!***** *BRPTOB*  ****  BRoadcast Pressure TO Bset of processors

!     Purpose.
!     --------
!               For the adjoint Horizontal Diffusion computations, the 
!               pressure at ground level is needed on all processors.
!               However, after the trgtol transpose only the  processors
!               with NPSP.eq.1 have this 2D field in their own memory.
!               Temperatures for all NFLEVG levels are also required on
!               all PE's. Both pressure and temperature fields are only
!               required for the local spectral coefficients (NSPEC2). 


!**   Interface.
!     ----------
!        *CALL* *BRPTOB(PPSP,PSPT,PSPTALLG)

!        Explicit arguments : PPSP - distributed surface pressure
!        -------------------- PSPT - distributed temperature
!                             PSPTALLG - temperatures for NFLEVG levels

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
!        MPP Group *METEO FRANCE*

!     Modifications.
!     --------------
!        Original   : 96-10-10 
!        L. Isaksen : 96-12-12  Temperature field added
!        M.Hamrud   : 00-02-02  Removal of MYSENDV etc.
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NPRCIDS  ,MYSETV   ,NPTRLL   ,NPSP, MYSETW
USE YOMTAG   , ONLY : MTAGBRPR
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE


IMPLICIT NONE


REAL_B,INTENT(INOUT) :: PPSP (:)
REAL_B,INTENT(IN)    :: PSPT  (:,:)
REAL_B,INTENT(OUT)   :: PSPTALLG(:,:)
LOGICAL,INTENT(IN),OPTIONAL    :: LTEMP




END SUBROUTINE BRPTOB
