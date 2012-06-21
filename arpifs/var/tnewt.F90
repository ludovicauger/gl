subroutine tnewt (px,pcost,pg,kn,knitout,knsmout,knitin,&
                  &simul,prosca,ctonb,ctcab,kdone,preduc,pdx,pdf1,&
                  &kmp,kinfo,ktbmin)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOPHLC   , ONLY : LSPHLC
USE YOMCOSJO , ONLY : LVARQCG  ,LQSCATT
USE YOMVAR   , ONLY : LAVCGL
USE YOMTNEWT , ONLY : MEMTN    ,GFULL    ,GFIRST   ,XFIRST
USE YOMIOMI  , ONLY : NMUPD
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


TYPE (distributed_vector), INTENT(INOUT) :: px,pg
REAL_B,                      INTENT(INOUT) :: pcost, pdx, pdf1
REAL_B,                      INTENT(IN)    :: preduc
INTEGER_M,                   INTENT(IN)    :: kn, knitout, knitin
INTEGER_M,                   INTENT(INOUT) :: knsmout, kmp, kinfo,ktbmin(5)
INTEGER_M,                   INTENT(OUT)   :: kdone

REAL_B :: zrm1, zrm2
parameter (zrm1=0.0001_JPRB,zrm2=0.9_JPRB)

INTEGER_M :: j, inmupd, jupd, imode, ismout, imem, ipair, itdone, io,&
        &isimdone, itout, idum, impres, imoderl, initin

REAL_B :: zepsg, zr1, zt, ztmin, ztmax, zcost, zalpha(MEMTN), zbeta, zps,&
        & zpcost_old, zcost_old, zrho

TYPE (distributed_vector) :: zumem(MIN(MEMTN,knitout))
TYPE (distributed_vector) :: zvmem(MIN(MEMTN,knitout))
TYPE (distributed_vector) :: zg,zxold,zgold,zd,&
                             &zwork1,zwork2,zdiag,&
                             &zybar(nmupd),zsbar(nmupd)

external simul,prosca,ctonb,ctcab

WRITE (NULOUT,*) 'tnewt: upper limit on outer iterations =',knitout
WRITE (NULOUT,*) 'tnewt: upper limit on outer simulations=',knsmout
WRITE (NULOUT,*) 'tnewt: upper limit on inner iterations =',knitin
WRITE (NULOUT,*) 'tnewt: outer level memory =',MEMTN
WRITE (NULOUT,*) 'tnewt: inner level memory =',NMUPD
WRITE (NULOUT,*) 'tnewt: norm reduction =',preduc

CALL ALLOCATE_VECTOR (gfull,kn)
CALL ALLOCATE_VECTOR (gfirst,kn)
CALL ALLOCATE_VECTOR (xfirst,kn)

DO J=1,MIN(MEMTN,KNITOUT)
  CALL ALLOCATE_VECTOR(zumem(J),kn)
  CALL ALLOCATE_VECTOR(zvmem(J),kn)
ENDDO

CALL ALLOCATE_VECTOR(zg,kn)
CALL ALLOCATE_VECTOR(zxold,kn)
CALL ALLOCATE_VECTOR(zgold,kn)
CALL ALLOCATE_VECTOR(zd,kn)
CALL ALLOCATE_VECTOR(zwork1,kn)
CALL ALLOCATE_VECTOR(zwork2,kn)
CALL ALLOCATE_VECTOR(zdiag,kn)

INMUPD=NMUPD

do jupd=1,inmupd
  CALL ALLOCATE_VECTOR(zybar(jupd),kn)
  CALL ALLOCATE_VECTOR(zsbar(jupd),kn)
enddo

imode = kINFO

ismout = 1
kdone  = 0
imem   = 0
initin = MAX(knitin,2)

DO itout=1,knitout
  WRITE (NULOUT,*) 'tnewt: start of outer iteration ',itout

  call CTONB (kn,px,zxold)
  call CTONB (kn,pg,zgold)

!--- apply the right hand BFGS matrix to the full gradient

  call CTONB (kn,pg,zwork2)

  ipair = imem
  DO j=1,MIN(itout-1,MEMTN)
    zalpha(ipair) = DOT_PRODUCT(zwork2,zumem(ipair))
    zwork2%local(:) = zwork2%local(:) - zalpha(ipair)*zvmem(ipair)%local(:)
    ipair = ipair-1
    if (ipair == 0) ipair=ipair+MEMTN
  ENDDO

  call CTCAB (kn,zwork2,gfull)

!--- calculate the simplified gradient at the starting point

  xfirst%local(:) = px%local(:)
  gfirst%local(:) = gfull%local(:)
  call simplify (.true.)
  call simul (idum,kn,px,zcost,zg,itout)
  gfirst%local(:) = zg%local(:)
  zcost_old = zcost

!--- minimize the simplified system

  zd%local(:) = px%local(:)
  zg%local(:) = gfull%local(:)
  itdone   = initin
  isimdone = 2*initin + 1
  zepsg = preduc
  kINFO = imode
  io = NULOUT

  CALL M1QN3(simul,prosca,ctonb,ctcab,kn,zd,zcost,zg,pDX,&
   &pDF1,zepsg,kMP,IO,kINFO,itdone,isimdone,kTBMIN,&
   &nmupd,inmupd,zdiag,zybar,zsbar)
  WRITE(UNIT=NULOUT,FMT='('' OUTPUT MODE OF M1QN3 '',I6)') kINFO

!--- apply the left hand BFGS matrix to get the descent direction

  zd%local(:) = zd%local(:)-px%local(:)

  call CTONB (kn,zd,zwork2)
  zwork2%local(:) = -zwork2%local(:)

  DO j=1,MIN(itout-1,MEMTN)
    ipair=1+MOD(ipair,MEMTN)
    zbeta = DOT_PRODUCT(zwork2,zvmem(ipair))
    zwork2%local(:) = zwork2%local(:) &
                   & +(zalpha(ipair)-zbeta)*zumem(ipair)%local(:)
  ENDDO

  zwork2%local(:) = -zwork2%local(:)
  call CTCAB (kn,zwork2,zd)

  if (ipair /= imem) call ABOR1 ('tnewt: ipair /= imem')

!--- If zd is not a descent direction, use the quasi-Newton direction.
!--- (Note: a descent direction is guaranteed for a convex simplified J.)

  call prosca (kn,zd,pg,zr1)

  if (zr1 >= _ZERO_) then
    WRITE (NULOUT,*) 'tnewt: WARNING zd not a descent direction'

    call CTONB (kn,gfull,zwork2)

    DO j=1,MIN(itout-1,MEMTN)
      ipair=1+MOD(ipair,MEMTN)
      zbeta = DOT_PRODUCT(zwork2,zvmem(ipair))
      zwork2%local(:) = zwork2%local(:) &
                     & +(zalpha(ipair)-zbeta)*zumem(ipair)%local(:)
    ENDDO

    call CTCAB (kn,zwork2,zd)
    zd%local(:) = -zd%local(:)
  endif

  pDF1 = min (_HALF_,(pcost-zcost)/itdone)
  if (mod(imode/2,2)  == 0) imode = imode+2

!--- line search along px(:)+tau*zd(:) to find an acceptable point

  zpcost_old = pcost
  ztmax = 1e20_JPRB
  zwork1%local(:) = ABS(zd%local(:))
  ztmin = 1e-7_JPRB/MAXVAL(zwork1)
  zt    = _ONE_
  impres = 4
  call simplify (.false.)

  WRITE (NULOUT,*) 'tnewt: start of line search: ismout=',ismout

  io = NULOUT

  call mlis0 (kn,simul,prosca,px,pcost,zr1,zt,ztmin,ztmax,zd,pg,&
   &zrm2,zrm1,impres,io,imoderl,ismout,knsmout,zg,&
   &itout,zwork1)

  if (zcost_old > zcost) then
    zrho = (zpcost_old - pcost)/(zcost_old - zcost)
  else
    zrho = _ONE_
  endif

  WRITE (NULOUT,*) 'tnewt: cost after line search=',pcost,' t=',zt
  WRITE (NULOUT,*) 'tnewt: ratio full/simple cost reduction=',zrho

  if (imoderl /= 0) THEN
    WRITE (NULOUT,*) 'tnewt: line search failed mode: ',imoderl
    EXIT
  endif

!--- Increase the number of inner iterations if the first guess for the line
!--- search was a good one and if the simplified function was a good
!--- approximation to the full function. Conversely, decrease the number of
!--- inner iterations if either of these conditions was not satisfied.

  if (zt > 0.9999_JPRB .AND. zrho > 0.8_JPRB ) then
    initin = MIN(initin+1,knitin)   
  else if (zt < 0.9999_JPRB .OR. zrho < 0.5_JPRB ) then
    initin = MAX(initin-1,2)
  endif

!--- save the vectors for the BFGS matrix

  if (MEMTN > 0) then
    imem = 1 + MOD(imem,MEMTN)
    call CTONB (kn,px,zwork1)
    call CTONB (kn,pg,zwork2)
    zwork1%local(:) = zwork1%local(:) - zxold%local(:)
    zwork2%local(:) = zwork2%local(:) - zgold%local(:)
    zps = _ONE_ / SQRT(DOT_PRODUCT (zwork1,zwork2))

    zumem(imem) = zwork1*zps
    zvmem(imem) = zwork2*zps
  endif

  kdone = kdone+1
ENDDO

do jupd=inmupd,1,-1
  CALL DEALLOCATE_VECTOR(zybar(jupd))
  CALL DEALLOCATE_VECTOR(zsbar(jupd))
enddo

CALL DEALLOCATE_VECTOR(zdiag)
CALL DEALLOCATE_VECTOR(zwork2)
CALL DEALLOCATE_VECTOR(zwork1)
CALL DEALLOCATE_VECTOR(zd)
CALL DEALLOCATE_VECTOR(zgold)
CALL DEALLOCATE_VECTOR(zxold)
CALL DEALLOCATE_VECTOR(zg)

DO J=MIN(MEMTN,kNITOUT),1,-1
  CALL DEALLOCATE_VECTOR(zumem(J))
  CALL DEALLOCATE_VECTOR(zvmem(J))
ENDDO

CALL DEALLOCATE_VECTOR (gfull)
CALL DEALLOCATE_VECTOR (gfirst)
CALL DEALLOCATE_VECTOR (xfirst)

call simplify (.false.)

return
end
