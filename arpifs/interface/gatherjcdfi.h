SUBROUTINE GATHERJCDFI(PJCCOST,PFJCCOSTG)

!**** *GATHERJCDFI*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERJCDFI(PJCCOST,PFJCCOSTG)

!        Explicit arguments :
!        --------------------
!        PJCCOST(NUMP)           : Local contribution to JC
!        PFJCCOSTG(0:NVARMAX)      : Global version of JC

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------

!     Modifications.
!     --------------
!        Original   : 99-01-12
!        J.N Thepaut: 99-06-24 : accomodate for cy20
!        C. Fischer : 99-08-05 : substitute nsmax by nvarmax for aladin/DM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NVARMAX    ,NUMP
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPRTRW
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,&
            &NALLMS   ,MYSENDA  ,MYRECVA  ,MYRECVSETA
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST


IMPLICIT NONE

REAL_B,INTENT(IN)  :: PJCCOST(:)
REAL_B,INTENT(OUT) :: PFJCCOSTG(0:NVARMAX)

END SUBROUTINE GATHERJCDFI
