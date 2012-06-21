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

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
USE YOMJG    , ONLY : NOFCEF   ,NPCKFFCE ,NEXPBFCE
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMFCEB  , ONLY : NLENFCEB ,FCEBUF   ,NSTAFCEB


IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: pscale



REAL_B :: zfce(NPROMA,NOFCEF)

!     LOCAL INTEGER SCALARS
INTEGER_M :: idum, iendc, iendrow, ilon, imaxrecs, imaxrexcs,&
             &ipct, ireads, irof, istc, istrow, jjpct, &
             &jk, jkglo, jlat, jlon

!     LOCAL LOGICAL SCALARS
LOGICAL :: lliofce=.false.

!     LOCAL REAL SCALARS
REAL_B :: zdum


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE


if (LMESSP) then

  do jkglo=1,NGPTOT,NPROMA
    ipct=1
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
     &NLENFCEB,NSTAFCEB(ipct),jkglo,lliofce,&
     &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
    do jk=istc,iendc
      zfce(jk,:)=pscale*zfce(jk,:)
    enddo
    call SC2WRG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
     &NLENFCEB,NSTAFCEB(ipct),jkglo,lliofce,&
     &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
  enddo

else

  do jjpct=NDGSA,NSLBR
    if (NSLBCT(3,jjpct) == 1) then
      istrow  = max(1,NSLBCT(1,jjpct))
      iendrow = min(NDGL,NSLBCT(2,jjpct))
      ipct    = jjpct
      istc    = NCIST(istrow)
      iendc   = NCIEND(iendrow)
      call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
       &NLENFCEB,NSTAFCEB(ipct),1,lliofce,&
       &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
      do jlat=istrow,iendrow
        ilon=NLOEN(jlat)
        irof=NSTABUF(jlat)
        do jlon=1,ilon
          irof = irof+1
          zfce(irof,:) = pscale*zfce(irof,:)
        enddo
        zfce(NSTABUF(jlat)       ,:) = zfce(NSTABUF(jlat)+ilon,:)
        zfce(NSTABUF(jlat)+ilon+1,:) = zfce(NSTABUF(jlat)+   1,:)
        zfce(NSTABUF(jlat)+ilon+2,:) = zfce(NSTABUF(jlat)+   2,:)
      enddo
      call SC2WRG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
       &NLENFCEB,NSTAFCEB(ipct),1,lliofce,&
       &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
    endif
  enddo

endif

return
end
