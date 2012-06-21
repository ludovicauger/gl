subroutine vec2gpfe (kstrowl,kendrowl,knumb,kstglo,pvor,pdiv,pt,pq,po3,psp)

!*** *VEC2GPFE*

!   Purpose.
!   --------
!      To transform a control vector to grid point space and accumulate
!      sums of squares of gridpoint values

!   Interface.
!   ----------

!      CALL VEC2GPFE

!   Explicit Arguments:
!                     kstrowl  - first latitude of computations
!                     kendrowl - first latitude of computations
!                     knumb    - number of values in buffer
!                     kstglo   - indexing for buffer: global start
!                     pvor     - gridpoint values of vorticity
!                     pdiv     - gridpoint values of divergence
!                     pt       - gridpoint values of temperature
!                     pq       - gridpoint values of relative humidity
!                     po3      - gridpoint values of ozone
!                     psp      - gridpoint values of LNSP

!   Implicit Arguments:
!                     fcebuf   - gridpoint buffer for background errors

!   Externals.
!   ----------

!   Reference.
!   ----------
!      RD Tech Memo 220.

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original:     98/06/23 (Based on VEC2GP)

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA   ,LSPO3
USE YOMCT0   , ONLY : LMESSP
USE YOMJG    , ONLY : NOFCEF   ,NPCKFFCE ,NEXPBFCE
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,NLATPBF
USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBD   ,NFCEBTU  ,&
            &NFCEBQ   ,NFCEBO3  ,NFCEBSPU ,FCEBUF   ,NSTAFCEB


IMPLICIT NONE


!--- arguments

INTEGER_M, INTENT(IN) :: kstrowl,kendrowl,knumb,kstglo
REAL_B, INTENT(IN), DIMENSION(NPROMA,NFLEVG) :: pvor,pdiv,pt,pq,po3
REAL_B, INTENT(IN), DIMENSION(NPROMA)        :: psp

!--- locals

REAL_B,TARGET  :: zfce   (NPROMA,NOFCEF)
REAL_B,POINTER :: zfcevor(:,:)
REAL_B,POINTER :: zfcediv(:,:)
REAL_B,POINTER :: zfceq  (:,:)
REAL_B,POINTER :: zfcet  (:,:)
REAL_B,POINTER :: zfceo3 (:,:)
REAL_B,POINTER :: zfcesp (:)

INTEGER_M :: ist, iend, istc, iendc, ipct, jlev, jrof, idum

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!--- point pointers at zfce

zfcevor=> zfce(:,NFCEBVO+1 : NFCEBVO+NFLEVG)
zfcediv=> zfce(:,NFCEBD +1 : NFCEBD +NFLEVG)
zfcet  => zfce(:,NFCEBTU+1 : NFCEBTU+NFLEVG)
zfceq  => zfce(:,NFCEBQ +1 : NFCEBQ +NFLEVG)
if (LSPO3) zfceo3 => zfce(:,NFCEBO3+1 : NFCEBO3+NFLEVG)
zfcesp => zfce(:,NFCEBSPU+1)

!--- read buffer

if (lmessp) then
  ist   = 1
  iend  = knumb
  istc  = 1
  iendc = knumb
  ipct  = 1
else
  ist   = NDIST(kstrowl)
  iend  = NDIEND(kendrowl)
  istc  = NCIST(kstrowl)
  iendc = NCIEND(kendrowl)
  ipct  = NLATPBF(kstrowl)
endif

call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
             &NLENFCEB,NSTAFCEB(ipct),kstglo,&
             &.FALSE.,istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

!--- accumulate

do jlev=1,NFLEVG
!OCL NOVREC
  do jrof=ist,iend
    zfcevor(jrof,jlev) = zfcevor(jrof,jlev) + pvor(jrof,jlev)**2
    zfcediv(jrof,jlev) = zfcediv(jrof,jlev) + pdiv(jrof,jlev)**2
    zfcet  (jrof,jlev) = zfcet(jrof,jlev)   + pt(jrof,jlev)**2
    zfceq  (jrof,jlev) = zfceq(jrof,jlev)   + pq(jrof,jlev)**2
    if (LSPO3) then
      zfceo3(jrof,jlev) = zfceo3(jrof,jlev) + po3(jrof,jlev)**2
    endif
  enddo
enddo

!OCL NOVREC
do jrof=ist,iend
  zfcesp(jrof) = zfcesp(jrof) + psp(jrof)**2
enddo

!--- write buffer

call SC2WRG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
             &NLENFCEB,NSTAFCEB(ipct),kstglo,&
             &.FALSE.,istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

return
end
