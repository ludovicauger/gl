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

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA   ,&
            &NSMAX    ,NSPEC2   ,NUMP
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
USE YOMCST   , ONLY : RPI
USE YOMVAR   , ONLY : NBGTRUNC
USE YOMJG    , ONLY : NOFCEF   ,NPCKFFCE ,NEXPBFCE
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMFCEB  , ONLY : NLENFCEB ,FCEBUF   ,NSTAFCEB
USE YOMDIMO  , ONLY : NMXTCHU


IMPLICIT NONE


INTEGER_M :: imaxrecs, ireads, idum, ipct, jkglo, istc, iendc,&
        &jk, j, jjpct, istrow, iendrow, jlat, ilon, irof, jlon,&
        &jmloc, im, jir, jn, inm
REAL_B ::    zdum, zfilt

REAL_B :: zfce(NPROMA,NOFCEF),zspec(NOFCEF,NSPEC2)
REAL_B, ALLOCATABLE :: zreel(:,:)

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE


!--- copy analysis errors into zreel

ALLOCATE (zreel(NBDYSZ,NOFCEF))

if (LMESSP) then

  ipct=1
  MESSP_LOOP_1 : do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
     &NLENFCEB,NSTAFCEB(ipct),jkglo,.FALSE.,&
     &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

    do jk=istc,iendc
!OCL NOVREC
      do j=1,NOFCEF
        zreel(jk+jkglo-1,j) = zfce(jk,j)
      enddo
    enddo
  enddo MESSP_LOOP_1

else

  SHMEM_LOOP_1 : do jjpct=NDGSA,NSLBR
    if (NSLBCT(3,jjpct) == 1) then
      istrow  = max(1,NSLBCT(1,jjpct))
      iendrow = min(NDGL,NSLBCT(2,jjpct))
      ipct    = jjpct
      istc    = NCIST(istrow)
      iendc   = NCIEND(iendrow)
      call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
       &NLENFCEB,NSTAFCEB(ipct),1,.FALSE.,&
       &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

      do jlat=istrow,iendrow
        ilon=NLOEN(jlat)
        irof=NSTABUF(jlat)
        do jlon=1,ilon
          irof = irof+1
!OCL NOVREC
          do j=1,NOFCEF
            zreel(jlon+NSTAGP(jlat),j) = zfce(irof,j)
          enddo
        enddo
      enddo
    endif
  enddo SHMEM_LOOP_1

endif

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

if (LMESSP) then

  ipct=1
  MESSP_LOOP_2 : do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
     &NLENFCEB,NSTAFCEB(ipct),jkglo,.FALSE.,&
     &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

    DO j=1,NOFCEF
      DO jk=istc,iendc
        zfce(jk,j) = zreel(jk+jkglo-1,j)
      ENDDO
    ENDDO
    call SC2WRG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
     &NLENFCEB,NSTAFCEB(ipct),jkglo,.FALSE.,&
     &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
  enddo MESSP_LOOP_2

else

  SHMEM_LOOP_2 : do jjpct=NDGSA,NSLBR
    if (NSLBCT(3,jjpct) == 1) then
      istrow  = max(1,NSLBCT(1,jjpct))
      iendrow = min(NDGL,NSLBCT(2,jjpct))
      ipct    = jjpct
      istc    = NCIST(istrow)
      iendc   = NCIEND(iendrow)
      call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
       &NLENFCEB,NSTAFCEB(ipct),1,.FALSE.,&
       &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

      DO jlat=istrow,iendrow
        ilon=NLOEN(jlat)
        irof=NSTABUF(jlat)
        DO jlon=1,ilon
          irof = irof+1
          DO j=1,NOFCEF
            zfce(irof,j) = zreel(jlon+NSTAGP(jlat),j)
          ENDDO
        ENDDO

        zfce(NSTABUF(jlat)       ,:) = zfce(NSTABUF(jlat)+ilon,:)
        zfce(NSTABUF(jlat)+ilon+1,:) = zfce(NSTABUF(jlat)+   1,:)
        zfce(NSTABUF(jlat)+ilon+2,:) = zfce(NSTABUF(jlat)+   2,:)
      enddo
      call SC2WRG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
       &NLENFCEB,NSTAFCEB(ipct),1,.FALSE.,&
       &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
    endif
  enddo SHMEM_LOOP_2

endif

DEALLOCATE (zreel)

return
end
