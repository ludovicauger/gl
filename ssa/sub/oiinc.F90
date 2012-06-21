SUBROUTINE OIINC(KOUT, kgrid_ptr,&
     &PTRIG, kdim, &
     &KDEP_OBS, KDEP_OBS_len, &
     &PDEPAR, PDIST, PINC)


#include "tsmbkind.h"

USE COMPHY   , ONLY : R_REARTH ,R_REARTH
USE YOMSSA   , ONLY : SIGMAB   ,SIGMAO   ,SIGMAB   ,SIGMAO
USE YOMARRAYS, ONLY : RLATLON
USE YOMNUMC
use yomiod, only : nstderr
use yomoml


IMPLICIT NONE

INTEGER_M, intent(in) :: kdim, KOUT, kgrid_ptr
REAL_B, intent(in)    :: PTRIG(:,:)
REAL_B, intent(in)    :: PDEPAR(:), PDIST(:)
INTEGER_M, intent(in) :: KDEP_OBS(:), KDEP_OBS_len
REAL_B, intent(out)   :: PINC
! === END OF INTERFACE BLOCK ===
INTERFACE
#include "equsolve.h"
END INTERFACE

REAL_B :: BO(kdim, KDEP_OBS_len)
REAL_B :: Bi(KDEP_OBS_len), zdep(KDEP_OBS_len)
REAL_B :: q(KDEP_OBS_len)
INTEGER_M :: n, i, j, jj, k, irow, iredo_count
INTEGER_M, parameter :: iredo_max = 1
REAL_B :: ZZCOSLAT, ZZSINLAT, ZZCOSLON, ZZSINLON
REAL_B ::  ZCOSLAT,  ZSINLAT,  ZCOSLON,  ZSINLON
REAL_B :: zdist, zposdef, zscan, zscaninv
REAL_B, parameter :: eps = 1e-20_JPRB
REAL_B :: zsigmaB2, zsigmaO2
REAL_B :: ztmp
REAL_B, parameter :: zcorr = 2

#include "stmfunc.h"

n = KDEP_OBS_len
irow = 0
iredo_count = 0

zsigmaB2 = sigmaB**2
zsigmaO2 = sigmaO**2

100 continue
zscan = 300000            ! In meters
zscaninv = 1/zscan
ztmp = -_HALF_ * (zscaninv * zscaninv)

do j=1,n
  zdist = PDIST(j)
!--      Bi(j) = zsigmaB2 * exp(-0.5D0 * (zdist * zscaninv)**2)
  Bi(j) = zsigmaB2 * exp(ztmp * (zdist * zdist))
  jj = KDEP_OBS(j)
  zdep(j) = PDEPAR(jj)
enddo

zscan = zscan/r_REARTH    ! In radians
zscaninv = 1/zscan
ztmp = -_HALF_ * (zscaninv * zscaninv)

do j=1,n
  jj = KDEP_OBS(j)
  ZZCOSLAT = PTRIG(jj,1)
  ZZSINLAT = PTRIG(jj,2)
  ZZCOSLON = PTRIG(jj,3)
  ZZSINLON = PTRIG(jj,4)

  BO(j,j) = zsigmaB2 + zsigmaO2
  do i=j+1,n
    k = KDEP_OBS(i)
    ZCOSLAT = PTRIG(k,1)
    ZSINLAT = PTRIG(k,2)
    ZCOSLON = PTRIG(k,3)
    ZSINLON = PTRIG(k,4)

    zdist = distance_angle(&
     &ZCOSLAT,  ZSINLAT,  ZCOSLON,  ZSINLON,&
     &ZZCOSLAT, ZZSINLAT, ZZCOSLON, ZZSINLON)

!--         BO(i,j) = zsigmaB2 * exp(-0.5D0 * (zdist * zscaninv)**2)
    BO(i,j) = zsigmaB2 * exp(ztmp * (zdist * zdist))
  enddo
enddo

!--   Apply small correction into the diagonal, if ill-conditioned BO-matrix
if (irow < 0) then
  j = abs(irow)
  BO(j,j) = BO(j,j) * ((1 + zcorr)*0.01_JPRB)
  irow = 0
endif


!--   Calculate solution from : [B + O] {q} = {departures}


!--   CALL SYMSOLVE(BO,kdim,n,zposdef,q,zdep,eps)
!--   irow = zposdef
CALL EQUSOLVE(BO,q,zdep,n,kdim,eps,irow)

if (irow < 0) then
!disable       call mp_setlock()
  1000 format(&
   &1x,'OIINC: Ill-conditioned BO-matrix while ',&
   &'processing grid point (LAT,LON)=(',f7.2,',',f7.2,')'/&
   &1x,'       Offending row no. j=',i6,&
   &', BO-diag(j,j)=',e20.10,' <= ',e20.10/&
   &1x,'       Recalculating solution by applying ',f5.2,&
   &'% correction to that row')
  j = abs(irow)
  write(KOUT,1000) RLATLON(:,kgrid_ptr), j, BO(j,j), eps, zcorr
!disable       call mp_unsetlock()

  iredo_count = iredo_count + 1
  if (iredo_count > iredo_max) then
!disable          call mp_setlock()
    write(nstderr,*)"OIINC: Too many redo's !!! Aborting ..."
!disable          call mp_unsetlock()
    call ENDRUN
  endif

  goto 100
endif

!                                      T
!--   Sum up the total increment = {Bi} {q}



PINC = DOT_PRODUCT(Bi,q)

END SUBROUTINE OIINC
