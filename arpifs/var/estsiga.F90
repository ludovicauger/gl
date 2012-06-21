subroutine estsiga (cdtype)

!*** *ESTSIGA*

!   Purpose.
!   --------
!      To estimate the standard deviations of background or analysis
!      error for those variable which are not explicit in Jb.

!   Interface.
!   ----------

!      CALL ESTSIGA (CDTYPE)
!      CHARACTER*2 CDTYPE

!          CDTYPE == 'an'   ==> calculate analysis errors
!          CDTYPE == 'bg'   ==> calculate background errors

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
!      Original   97-02-24
!     E. Andersson 98-06-22 : Radiance and tcw Bg errors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMGEM   , ONLY :    NGPTOT
USE YOMVAR   , ONLY : NOANEF   ,NFGFCLEN
USE YOMJG    , ONLY : FCEMN    ,NOFCEF
USE YOMANEB  , ONLY : NANEBU   ,NANEBV   ,NANEBZ   ,&
 & NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,ANEBUF  
USE YOMFCEB  , ONLY : FCEBUF
USE YOMGC    , ONLY : GEMU     ,GM

!-----------------------------------------------------------------------

IMPLICIT NONE

! * PARAMETER INTEGER SCALARS:
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDTYPE 
INTEGER(KIND=JPIM), PARAMETER :: JPVARS=8

REAL(KIND=JPRB) :: zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)

INTEGER(KIND=JPIM) :: ioff_l(JPVARS)

INTEGER(KIND=JPIM) :: ipct,istc,iendc,ioff,jkglo,jk,jvar,jlev

REAL(KIND=JPRB) :: zgrow,zdt,zreduc
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESTSIGA',0,ZHOOK_HANDLE)
ioff_l=(/NANEBU,NANEBV,NANEBZ,NANEBSP,NANEBT,NANEBVO,NANEBQ,NANEBO3/)

!--- zgrow   = error growth rate time constant (per day) and
!--- zdt     = time between analysis cycles (days)

zgrow     =  0.4_JPRB
zdt       =  NFGFCLEN/24.0_JPRB

if (CDTYPE == 'an') then
  zreduc = exp(-zgrow*zdt)
else
  zreduc = 1.0_JPRB
endif

!--- calculate standard deviations of analysis error

ipct=1
MESSP_LOOP : do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (ANEBUF,ipct,jkglo,istc,iendc,zane)
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (FCEBUF,ipct,jkglo,istc,iendc,zfce)

  do jvar=1,JPVARS
    ioff=ioff_l(jvar)
    do jlev=1,NFLEVG
      do jk=istc,iendc
        if (ioff == NANEBU .or. ioff == NANEBV) then
          zane(jk,jlev+ioff) = zane(jk,jlev+NANEBVO)&
           & *( GM(jkglo-1+jk)&
           & *FCEMN%U(jlev)&
           & /FCEMN%VO(jlev) )**2  
        ELSEIF (ioff == NANEBZ) then
          zane(jk,jlev+ioff) =&
           & 0.20_JPRB*(zreduc*FCEMN%Z(jlev))**2 &
           & +0.80_JPRB*2.0_JPRB*zane(jk,jlev+NANEBVO)&
           & *( GEMU(jkglo-1+jk)&
           & *FCEMN%Z(jlev)&
           & /FCEMN%VO(jlev) )**2  
        ELSEIF (ioff == NANEBT) then
          zane(jk,jlev+ioff) =&
           & 0.20_JPRB*(zreduc*FCEMN%T(jlev))**2 &
           & +0.80_JPRB*2.0_JPRB*zane(jk,jlev+NANEBVO)&
           & *( GEMU(jkglo-1+jk)&
           & *FCEMN%T(jlev)&
           & /FCEMN%VO(jlev) )**2  
        ELSEIF (ioff == NANEBVO) then
          continue
        ELSEIF (ioff == NANEBQ) then
          continue
        ELSEIF (ioff == NANEBO3) then
! Something is needed here if we are going to cycle O3-errors sensibly
! in the case of NBGVECS=0. (=not randomization).
! The zane computed here should reflect total o3 (bal+unbal), to be inflated
! in estsig, and then used in BGQC-checks in subsequent screening.
          continue
        else
          continue
        endif
      enddo
    enddo
    if (ioff == NANEBSP) then
      do jk=istc,iendc
        zane(jk,1+ioff)=zane(jk,NFLEVG+NANEBZ)&
         & *(FCEMN%PS/FCEMN%Z(NFLEVG))**2  
      enddo
    endif
  enddo
  call SC2WRG (ANEBUF,ipct,jkglo,istc,iendc,zane)
enddo MESSP_LOOP

IF (LHOOK) CALL DR_HOOK('ESTSIGA',1,ZHOOK_HANDLE)
end subroutine estsiga
