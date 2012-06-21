subroutine vec2gpfe (knumb,kstglo,pvor,pdiv,pt,pq,po3,psp)

!*** *VEC2GPFE*

!   Purpose.
!   --------
!      To transform a control vector to grid point space and accumulate
!      sums of squares of gridpoint values

!   Interface.
!   ----------

!      CALL VEC2GPFE

!   Explicit Arguments:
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMJG    , ONLY : NOFCEF
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBD   ,NFCEBTU  ,&
 & NFCEBQ   ,NFCEBO3  ,NFCEBSPU ,FCEBUF  
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

!--- arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(NPROMA) 
!--- locals

REAL(KIND=JPRB),TARGET  :: zfce   (NPROMA,NOFCEF)
REAL(KIND=JPRB),POINTER :: zfcevor(:,:)
REAL(KIND=JPRB),POINTER :: zfcediv(:,:)
REAL(KIND=JPRB),POINTER :: zfceq  (:,:)
REAL(KIND=JPRB),POINTER :: zfcet  (:,:)
REAL(KIND=JPRB),POINTER :: zfceo3 (:,:)
REAL(KIND=JPRB),POINTER :: zfcesp (:)

INTEGER(KIND=JPIM) :: ist, iend, istc, iendc, ipct, jlev, jrof
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
!     ------------------------------------------------------------------

!--- point pointers at zfce

IF (LHOOK) CALL DR_HOOK('VEC2GPFE',0,ZHOOK_HANDLE)
zfcevor=> zfce(:,NFCEBVO+1 : NFCEBVO+NFLEVG)
zfcediv=> zfce(:,NFCEBD +1 : NFCEBD +NFLEVG)
zfcet  => zfce(:,NFCEBTU+1 : NFCEBTU+NFLEVG)
zfceq  => zfce(:,NFCEBQ +1 : NFCEBQ +NFLEVG)
if (YO3%LSPJB) zfceo3 => zfce(:,NFCEBO3+1 : NFCEBO3+NFLEVG)
zfcesp => zfce(:,NFCEBSPU+1)

!--- read buffer

ist   = 1
iend  = knumb
istc  = 1
iendc = knumb
ipct  = 1

call SC2RDG (FCEBUF,ipct,kstglo,istc,iendc,zfce)

!--- accumulate

do jlev=1,NFLEVG
!OCL NOVREC
  do jrof=ist,iend
    zfcevor(jrof,jlev) = zfcevor(jrof,jlev) + pvor(jrof,jlev)**2
    zfcediv(jrof,jlev) = zfcediv(jrof,jlev) + pdiv(jrof,jlev)**2
    zfcet  (jrof,jlev) = zfcet(jrof,jlev)   + pt(jrof,jlev)**2
    zfceq  (jrof,jlev) = zfceq(jrof,jlev)   + pq(jrof,jlev)**2
    if (YO3%LSPJB) then
      zfceo3(jrof,jlev) = zfceo3(jrof,jlev) + po3(jrof,jlev)**2
    endif
  enddo
enddo

!OCL NOVREC
do jrof=ist,iend
  zfcesp(jrof) = zfcesp(jrof) + psp(jrof)**2
enddo

!--- write buffer

call SC2WRG (FCEBUF,ipct,kstglo,istc,iendc,zfce)

IF (LHOOK) CALL DR_HOOK('VEC2GPFE',1,ZHOOK_HANDLE)
end subroutine vec2gpfe
