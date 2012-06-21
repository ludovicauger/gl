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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NPROMA   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMGEM   , ONLY :    NGPTOT
USE YOMCST   , ONLY : RPI
USE YOMVAR   , ONLY : NBGTRUNC
USE YOMJG    , ONLY : NOFCEF
USE YOMFCEB  , ONLY : FCEBUF
!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ipct, jkglo, istc, iendc, jk, j, jmloc, im, jir, jn, inm

REAL(KIND=JPRB) :: zfilt

REAL(KIND=JPRB) :: zfce(NPROMA,NOFCEF),zspec(NOFCEF,NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: zreel(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "reespe.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "speree.intfb.h"

!-----------------------------------------------------------------------

!--- copy analysis errors into zreel

IF (LHOOK) CALL DR_HOOK('FLTFCERR',0,ZHOOK_HANDLE)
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

zspec(:,:) = 0.0_JPRB   ! Protection for NPROCB > 1
call REESPE (NOFCEF,NOFCEF,zspec,zreel)

DO jmloc=1,NUMP
  im=MYMS(jmloc)
  do jir=0,MIN(1,im)
    do jn=im,NSMAX
      zfilt = cos(0.5_JPRB*RPI*REAL(MIN(jn,NBGTRUNC),JPRB)&
       & /REAL(NBGTRUNC,JPRB)        )**2  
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

IF (LHOOK) CALL DR_HOOK('FLTFCERR',1,ZHOOK_HANDLE)
end SUBROUTINE FLTFCERR
