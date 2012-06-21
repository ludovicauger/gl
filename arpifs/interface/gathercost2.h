SUBROUTINE GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!**** *GATHERCOST2*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           The global versions will be available on all PE's.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!        Explicit arguments :
!        --------------------
!        PFSPALT(NFLEVL,:,NUMP)       : Local part of ALT cost function
!        PFSPSUR(NFD2D,NUMP)          : Local part of SUR cost function
!        PSPALTG(NFLEVG,:,0:NVARMAX)  : Global version of cost function
!        PSPSURG(NFD2D,0:NVARMAX)     : Global version of cost function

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
!        L. Isaksen : 96-07-07
!        C. Fischer : 99-06-21 nvarmax for global cost function (aladin)
!        G. Mozdzynski : 00-08-09 support use by dfi
!        D.Dent     : 00-09-01  MPE to MPL conversion
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NF3D     ,NS3D     ,NFD2D    ,&
            &NVARMAX  ,NUMP
USE YOMCT0   , ONLY : NPROC
USE YOMLAP   , ONLY : MYMS
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,NUMPP    ,NPTRMS   ,&
            &NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,MYSENDG  ,&
            &MYRECVG  ,MYSETV   ,NBSETSP
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

REAL_B,INTENT(IN)  :: PFSPALT(:,:,:)
REAL_B,INTENT(IN)  :: PFSPSUR(:,:)
REAL_B,INTENT(OUT) :: PSPALTG(:,:,:)
REAL_B,INTENT(OUT) :: PSPSURG(:,:)

END SUBROUTINE GATHERCOST2
