subroutine scalefe (pscale)

!*** *SCALEAE*

!   Purpose.
!   --------
!      To multiply the variances of background
!      error in yomfceb by 'pscale'.

!   Interface.
!   ----------

!      CALL SCALEFE (PSCALE)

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
!      Original   98-06-23

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMJG    , ONLY : NOFCEF
USE YOMFCEB  , ONLY : FCEBUF


IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: pscale



REAL_B :: zfce(NPROMA,NOFCEF)

!     LOCAL INTEGER SCALARS
INTEGER_M :: idum, iendc, iendrow, ilon, imaxrecs, imaxrexcs,&
             &ipct, ireads, irof, istc, istrow, jjpct, &
             &jk, jkglo, jf

!     LOCAL LOGICAL SCALARS
LOGICAL :: lliofce=.false.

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
  call SC2RDG (FCEBUF,ipct,jkglo,istc,iendc,zfce)
  do jf=1,NOFCEF
    do jk=istc,iendc
      zfce(jk,jf)=pscale*zfce(jk,jf)
    enddo
  enddo
  call SC2WRG (FCEBUF,ipct,jkglo,istc,iendc,zfce)
enddo


return
end
