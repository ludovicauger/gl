subroutine scaleae (pscale)

!*** *SCALEAE*

!   Purpose.
!   --------
!      To multiply the variances of background/analysis/forecast
!      error in yomaneb by 'pscale'.

!   Interface.
!   ----------

!      CALL SCALEAE (PSCALE)

!   Externals.
!   ----------
!      SC2RDG
!      SC2WRG

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   96-03-28
!      L. Isaksen 96-05-05  Adapted for Message Passing

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMVAR   , ONLY : NOANEF
USE YOMANEB  , ONLY : ANEBUF


IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: pscale



REAL_B :: zane(NPROMA,NOANEF)

!     LOCAL INTEGER SCALARS
INTEGER_M :: idum, iendc, iendrow, ilon, imaxrecs, imaxrexcs,&
             &ipct, ireads, irof, istc, istrow, jjpct, &
             &jk, jkglo, jf

!     LOCAL REAL SCALARS
REAL_B :: zdum


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE


ipct=1
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (ANEBUF,ipct,jkglo,istc,iendc,zane)
  do jf=1,NOANEF
    do jk=istc,iendc
      zane(jk,jf)=pscale*zane(jk,jf)
    enddo
  enddo
  call SC2WRG (ANEBUF,ipct,jkglo,istc,iendc,zane)
enddo


return
end
