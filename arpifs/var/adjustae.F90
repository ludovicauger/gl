subroutine adjustae

!*** *ADJUSTAE*

!   Purpose.
!   --------
!      To adjust the global mean analysis error standard deviations so
!      they match a global mean calculated from the Hessian

!   Interface.
!   ----------

!      CALL ADJUSTAE

!   Externals.
!   ----------

!      REESPE SC2RDG SC2WRG MIO routines SETRAN

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   99-01-20

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,&
            &NPROMA   ,NFLSUR   ,NFLEVL
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NGPTOTG
USE YOMVAR   , ONLY : NOANEF   ,NPCKFANE ,NEXPBANE ,&
            &NFGFCLEN,NITADJAE ,NSIM4D, LBGM
USE YOMJG    , ONLY : FCEMN    ,NFCEMVO
USE YOMDYN   , ONLY : TSTEP
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMANEB  , ONLY : NLENANEB ,NANEBVO  ,ANEBUF   ,NSTAANEB
USE YOMMP    , ONLY : NPRCIDS  ,NSTA     ,NONL     ,NPTRFRSTLAT,&
            &NFRSTLAT ,NLSTLAT  ,MYSETA   ,MYSETB   ,MYLEVS
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,LMESSP
USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NSPEC2
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NGPTOTMX
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR
USE YOMCVA   , ONLY : NVADIM
USE YOMLUN   , ONLY : NULOUT
USE YOMGC    , ONLY : GAW
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


INTEGER_M :: imaxrecs, ireads, idum, ipct, jkglo, istc, iendc, jk,&
        &jlev, jjpct, istrow, iendrow, jlat, jlon, irof, ilon,&
        &IAPROC, IBPROC, IOFF, ILAST, J, IGLOFF, IGL1, IGL2,&
        &ILEN, ILOFF, JGL, ITOTADD, jlloc, ilev, jsp, iter
REAL_B ::    zdum, zmean, zda, ZR, ZEPS, zgolubu, zgolubl, zscale,zcost

REAL_B :: zane(NPROMA,NOANEF), zspec(NFLEVG,NSPEC2),&
     &zgrid(NGPTOT,NFLEVG), zrandom(NGPTOTG)

TYPE (DISTRIBUTED_VECTOR) :: ZLANCZOS, ZVAZX, ZVAZG

INTERFACE
#include "sc2rdg.h"
END INTERFACE

call setran (0)

!--- Calculate a weighted global mean vorticity analysis error

if (LMESSP) then

  zmean = _ZERO_
  ipct=1
  MESSP_LOOP_1 : do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG (NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
     &NLENANEB,NSTAANEB(ipct),jkglo,.FALSE.,&
     &istc,iendc,NPCKFANE,NEXPBANE,zane)

    do jk=istc,iendc
      zda = GAW(JKGLO-1+JK)
      do jlev=1,NFLEVG
        zgrid(jk+jkglo-1,jlev) = zda/FCEMN(JLEV,NFCEMVO)**2
        zmean = zmean + zane(jk,jlev+NANEBVO)*zda/FCEMN(JLEV,NFCEMVO)**2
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
      call SC2RDG (NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
       &NLENANEB,NSTAANEB(ipct),1,.FALSE.,&
       &istc,iendc,NPCKFANE,NEXPBANE,zane)

      do jlat=istrow,iendrow
        ilon=NLOEN(jlat)
        irof=NSTABUF(jlat)
        do jlon=1,ilon
          zda = GAW(JLON+NSTAGP(JLAT))
          irof = irof+1
          do jlev=1,NFLEVG
            zgrid(jlon+NSTAGP(jlat),jlev) =zda/FCEMN(JLEV,NFCEMVO)**2
            zmean = zmean + zane(irof,jlev+NANEBVO)&
             &*zda/FCEMN(JLEV,NFCEMVO)**2
          enddo
        enddo
      enddo
    endif
  enddo SHMEM_LOOP_1

endif

write (NULOUT,*) 'ADJUSTAE: weighted mean analysis error=',zmean

!--- Generate the random vector for the randomized trace calculation

IAPROC=MYSETA
IBPROC=MYSETB

IOFF = 0
IF(IAPROC > 1) THEN
  IF( NLSTLAT(IAPROC-1) == NFRSTLAT(IAPROC) )THEN
    ILAST = NLSTLAT(IAPROC-1)-1
  ELSE
    ILAST = NLSTLAT(IAPROC-1)
  ENDIF
  DO J=NFRSTLAT(1),ILAST
    IOFF = IOFF+NLOENG(J)
  ENDDO
ENDIF
IGLOFF = NPTRFRSTLAT(IAPROC)
IGL1 = NFRSTLAT(IAPROC)
IGL2 = NLSTLAT(IAPROC)

DO jlev=1,NFLEVG
  CALL RANDOM_NUMBER (zrandom)
  ILEN = 0
  ILOFF = 0
  DO JGL=IGL1,IGL2
    DO JLON=1,NONL(IGLOFF+JGL-IGL1,IBPROC)
      ZR = ZRANDOM(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,IBPROC)+JLON-1)
      IF (ZR < _HALF_) ZGRID(ILEN+JLON,jlev) =-ZGRID(ILEN+JLON,jlev)
    ENDDO
    ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,IBPROC)
    ILOFF = ILOFF + NLOENG(JGL)
  ENDDO
ENDDO

!--- Transform to spectral coefficients

call REESPE (NFLSUR,NFLEVG,zspec,zgrid)

!--- Get the random vector into SPA3 and SPA2

SPA3(:,:,:) = _ZERO_
SPA2  (:,:) = _ZERO_

do jlloc=1,NFLEVL
  ilev=MYLEVS(jlloc)
  do jsp=1,NSPEC2
    spvor(jlloc,jsp) = zspec(ilev,jsp)
  enddo
enddo

!--- Transport with the adjoint model

IF (LBGM) THEN
  CALL ABOR1 ('SORRY: LBGM AND LADJUSTAE NOT YET CODED')
ENDIF

!--- Transform to control space and extract into ZLANCZOS

call ALLOCATE_VECTOR (ZLANCZOS,NVADIM)
call CHAVAR (ZLANCZOS)

!--- evaluate the weighted mean analysis error

ZEPS = 1e-12_JPRB
ITER = NITADJAE
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1

call ALLOCATE_VECTOR (ZVAZX,NVADIM)
call ALLOCATE_VECTOR (ZVAZG,NVADIM)

CALL SIM4D(4,NVADIM,ZVAZX,ZCOST,ZVAZG,NSIM4D)

call congrad (ZVAZX,ZVAZG,ZLANCZOS,ZEPS,ITER,ZGOLUBU,ZGOLUBL,&
              &.FALSE., .FALSE.)

write (NULOUT,*) 'ADJUSTAE: bounds on weighted mean=',zgolubu,zgolubl

if ((ZGOLUBU-ZGOLUBL) > 1e-2_JPRB*(ZGOLUBU+ZGOLUBL)) then
  write (NULOUT,*) 'ADJUSTAE: WARNING - bounds have not converged'
endif

zscale=SQRT(zgolubu*zgolubl)/zmean

write (NULOUT,*) 'ADJUSTAE: scaling analysis variances by: ',zscale

call scaleae (zscale)

CALL DEALLOCATE_VECTOR(ZLANCZOS)
CALL DEALLOCATE_VECTOR(ZVAZX)
CALL DEALLOCATE_VECTOR(ZVAZG)

return
end subroutine adjustae
