SUBROUTINE FLTFCERR

!*** *FLTBGERR*

!   Purpose.
!   --------
!      To apply a spectral filter to the standard deviations of
!      background error. This removes much of the random noise produced
!      by the randomization method.

!   Interface.
!   ----------

!      CALL ADVSIGA

!   Externals.
!   ----------

!      MIO routines  SC2RDG SC2WRG

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   98-07-27 (based on FLTBGERR)

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT
USE YOMCST   , ONLY : RPI
USE YOMVAR   , ONLY : NBGTRUNC
USE YOMJG    , ONLY : NOFCEF
USE YOMFCEB  , ONLY : FCEBUF
USE YOMDIMO  , ONLY : NMXTCHU

!-----------------------------------------------------------------------

IMPLICIT NONE

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ipct, jkglo, istc, iendc, jk, j, jmloc, im, jir, jn, inm

! * LOCAL REAL SCALARS:
REAL_B :: zfilt

! * LOCAL REAL ARRAYS:
REAL_B :: zfce(NPROMA,NOFCEF),zspec(NOFCEF,NSPEC2)
REAL_B, ALLOCATABLE :: zreel(:,:)

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!-----------------------------------------------------------------------

!--- copy analysis errors into zreel

ALLOCATE (zreel(NGPTOT,NOFCEF))

ipct=1
MESSP_LOOP_1 : do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (FCEBUF,ipct,jkglo,istc,iendc,zfce)

  do j=1,NOFCEF
    do jk=istc,iendc
      zreel(jk+jkglo-1,j) = zfce(jk,j)
    enddo
  enddo
enddo MESSP_LOOP_1

!--- filter

zspec(:,:) = _ZERO_   ! Protection for NPROCB > 1
call REESPE (NOFCEF,NOFCEF,zspec,zreel)

DO jmloc=1,NUMP
  im=MYMS(jmloc)
  do jir=0,MIN(1,im)
    do jn=im,NSMAX
      zfilt = cos(_HALF_*RPI*REAL(MIN(jn,NBGTRUNC),JPRB)&
       &/REAL(NBGTRUNC,JPRB)        )**2
      inm  = NASM0(im)+(jn-im)*2+jir
      zspec(:,inm) = zspec(:,inm) * zfilt
    enddo
  enddo
enddo

call SPEREE (NOFCEF,NOFCEF,zspec,zreel)

!--- copy errors back into the analysis error buffer


ipct=1
MESSP_LOOP_2 : do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (FCEBUF,ipct,jkglo,istc,iendc,zfce)

  DO j=1,NOFCEF
    DO jk=istc,iendc
      zfce(jk,j) = zreel(jk+jkglo-1,j)
    ENDDO
  ENDDO
  call SC2WRG (FCEBUF,ipct,jkglo,istc,iendc,zfce)
enddo MESSP_LOOP_2


DEALLOCATE (zreel)

return
end
