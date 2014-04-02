subroutine estsiga (cdtype)

!*** *ESTSIGA*

!   Purpose.
!   --------
!      To estimate the standard deviations of background or analysis
!      error for those variable which are not explicit in Jb.

!   Interface.
!   ----------

!      CALL ESTSIGA (...)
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
!    Mike Fisher *ECMWF*
!    Original   97-02-24

!   Modifications.
!   --------------
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!    A.Innessi     29-Jan-2013 Add CHEM fields
!    T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMVAR   , ONLY : NOANEF, NFGFCLEN
USE YOMJG    , ONLY : JB_STRUCT, JPAEROCV
USE YOMANEB  , ONLY : NANEBU, NANEBV, NANEBZ, NANEBQ, NANEBT, NANEBVO, &
 & NANEBO3, NANEBSP, ANEBUF, NANEBGHG ,NANEBGRG, NANEBAERO, NANEBCHEM
USE YOMGRIB  , ONLY : NGRBVO
USE YOM_YGFL , ONLY : JPGHG, JPGRG,JPCHEM_ASSIM

!-----------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=2)  ,INTENT(IN)    :: CDTYPE 
INTEGER(KIND=JPIM), PARAMETER :: JPVARS=8+JPGHG+JPGRG+JPAEROCV+JPCHEM_ASSIM

REAL(KIND=JPRB) :: zane(YRDIM%NPROMA,NOANEF),zfce(YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: ioff_l(JPVARS)

INTEGER(KIND=JPIM) :: istc,iendc,ioff,jkglo,jk,jvar,jlev, &
                    & JFIELD,IPTJBVO

REAL(KIND=JPRB) :: zgrow,zdt,zreduc
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------

ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('ESTSIGA',0,ZHOOK_HANDLE)
ioff_l=(/NANEBU,NANEBV,NANEBZ,NANEBSP,NANEBT,NANEBVO,NANEBQ,NANEBO3,NANEBGHG,NANEBGRG,NANEBAERO,NANEBCHEM/)

!--- look up varaibles in SPJB_VARS_INFO

IPTJBVO = HUGE(IPTJBVO)
DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE_FCE==NGRBVO) THEN
    IPTJBVO=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO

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

MESSP_LOOP : do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (ANEBUF,jkglo,istc,iendc,zane)
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (JB_STRUCT%JB_DATA%FCEBUF,jkglo,istc,iendc,zfce)

  do jvar=1,JPVARS
    ioff=ioff_l(jvar)
    do jlev=1,NFLEVG
      do jk=istc,iendc
        if (ioff == NANEBU .or. ioff == NANEBV) then
          IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
            zane(jk,jlev+ioff) = zane(jk,jlev+NANEBVO)&
             & *( YRGSGEOM_NB%GM(jkglo-1+jk)&
             & *JB_STRUCT%FCEMN%U(jlev)&
             & /JB_STRUCT%JB_DATA%FCEMN3D(jlev,iptjbvo) )**2  
          ELSE
            CALL ABOR1 ('BEHAVIOUR NOT DEFINED FOR VORTICITY NOT IN JB: 1')
          ENDIF
        ELSEIF (ioff == NANEBZ) then
          IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
            zane(jk,jlev+ioff) =&
             & 0.20_JPRB*(zreduc*JB_STRUCT%FCEMN%Z(jlev))**2 &
             & +0.80_JPRB*2.0_JPRB*zane(jk,jlev+NANEBVO)&
             & *( YRGSGEOM_NB%GEMU(jkglo-1+jk)&
             & *JB_STRUCT%FCEMN%Z(jlev)&
             & /JB_STRUCT%JB_DATA%FCEMN3D(jlev,iptjbvo) )**2  
          ELSE
            CALL ABOR1 ('BEHAVIOUR NOT DEFINED FOR VORTICITY NOT IN JB: 2')
          ENDIF
        ELSEIF (ioff == NANEBT) then
          IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
            zane(jk,jlev+ioff) =&
             & 0.20_JPRB*(zreduc*JB_STRUCT%FCEMN%T(jlev))**2 &
             & +0.80_JPRB*2.0_JPRB*zane(jk,jlev+NANEBVO)&
             & *( YRGSGEOM_NB%GEMU(jkglo-1+jk)&
             & *JB_STRUCT%FCEMN%T(jlev)&
             & /JB_STRUCT%JB_DATA%FCEMN3D(jlev,iptjbvo) )**2  
          ELSE
            CALL ABOR1 ('BEHAVIOUR NOT DEFINED FOR VORTICITY NOT IN JB: 3')
          ENDIF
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
         & *(JB_STRUCT%FCEMN%PS/JB_STRUCT%FCEMN%Z(NFLEVG))**2  
      enddo
    endif
  enddo
  call SC2WRG (ANEBUF,jkglo,istc,iendc,zane)
enddo MESSP_LOOP

IF (LHOOK) CALL DR_HOOK('ESTSIGA',1,ZHOOK_HANDLE)
END ASSOCIATE
end subroutine estsiga
