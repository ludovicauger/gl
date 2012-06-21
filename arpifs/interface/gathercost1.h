SUBROUTINE GATHERCOST1(KDIM,PJBCOST,PJCCOST,PFJBCOSTG,PFJCCOSTG)

!**** *GATHERCOST1*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST1(KDIM,PJBCOST,PJCCOST,PFJBCOSTG,PFJCCOSTG)

!        Explicit arguments :
!        --------------------
!        KDIM  ( NF3D+NFD2D or NF3D+NFD2D+NFC2D ) : Dimension
!        PJBCOST(KDIM,NUMP)      : Local contribution to JB
!        PJCCOST(KDIM,NUMP)      : Local contribution to JC
!        PFJBCOSTG(KDIM,0:NVARMAX) : Global version of JB
!        PFJCCOSTG(KDIM,0:NVARMAX) : Global version of JC

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPL_SEND, MPL_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-04-04
!        L. Isaksen : 96-07-07 Fix and cleaning
!        C. Fischer : 99-06-21 nvarmax for global cost function (aladin)
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NVARMAX  ,NUMP
USE YOMCT0   , ONLY : NPRTRW
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,&
            &NALLMS ,MYSETV,MYSETW
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST
USE MPL_MODULE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM


REAL_B,INTENT(IN)  :: PJBCOST(:,:)
REAL_B,INTENT(IN)  :: PJCCOST(:,:)
REAL_B,INTENT(OUT) :: PFJBCOSTG(KDIM,0:NVARMAX)
REAL_B,INTENT(OUT) :: PFJCCOSTG(KDIM,0:NVARMAX)

END SUBROUTINE GATHERCOST1
