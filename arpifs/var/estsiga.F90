SUBROUTINE ESTSIGA(YDGEOMETRY,CDTYPE)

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
!    A.Inness      29-Jan-2013 Add CHEM fields
!    T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!    O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMVAR   , ONLY : NOANEF, NFGFCLEN
USE YOMJG    , ONLY : JB_STRUCT, JPAEROCV
USE YOMANEB  , ONLY : NANEBU, NANEBV, NANEBZ, NANEBQ, NANEBT, NANEBVO,&
 & NANEBO3, NANEBSP, ANEBUF, NANEBGHG ,NANEBAERO, NANEBCHEM
USE YOMGRIB  , ONLY : NGRBVO
USE YOM_YGFL , ONLY : YGFL, JPGHG, JPCHEM_ASSIM

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDTYPE 
INTEGER(KIND=JPIM), PARAMETER :: JPVARS=8+JPGHG+JPAEROCV+JPCHEM_ASSIM

REAL(KIND=JPRB) :: ZANE(YDGEOMETRY%YRDIM%NPROMA,NOANEF),ZFCE(YDGEOMETRY%YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: IOFF_L(JPVARS)

INTEGER(KIND=JPIM) :: ISTC,IENDC,IOFF,JKGLO,JK,JVAR,JLEV,&
                    & JFIELD,IPTJBVO

REAL(KIND=JPRB) :: ZGROW,ZDT,ZREDUC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESTSIGA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT)

IOFF_L=(/NANEBU,NANEBV,NANEBZ,NANEBSP,NANEBT,NANEBVO,NANEBQ,NANEBO3,NANEBGHG,NANEBAERO,NANEBCHEM/)

!--- look up varaibles in SPJB_VARS_INFO

IPTJBVO = HUGE(IPTJBVO)
DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE_FCE==NGRBVO) THEN
    IPTJBVO=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO

!--- zgrow   = error growth rate time constant (per day) and
!--- zdt     = time between analysis cycles (days)

ZGROW     =  0.4_JPRB
ZDT       =  NFGFCLEN/24.0_JPRB

IF (CDTYPE == 'an') THEN
  ZREDUC = EXP(-ZGROW*ZDT)
ELSE
  ZREDUC = 1.0_JPRB
ENDIF

!--- calculate standard deviations of analysis error

MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(YDGEOMETRY%YRDIM,ANEBUF,JKGLO,ISTC,IENDC,ZANE)
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(YDGEOMETRY%YRDIM,JB_STRUCT%JB_DATA%FCEBUF,JKGLO,ISTC,IENDC,ZFCE)

  DO JVAR=1,JPVARS
    IOFF=IOFF_L(JVAR)
    DO JLEV=1,NFLEVG
      DO JK=ISTC,IENDC
        IF (IOFF == NANEBU .OR. IOFF == NANEBV) THEN
          IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
            ZANE(JK,JLEV+IOFF) = ZANE(JK,JLEV+NANEBVO)&
             & *( YRGSGEOM_NB%GM(JKGLO-1+JK)&
             & *JB_STRUCT%FCEMN%U(JLEV)&
             & /JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJBVO) )**2  
          ELSE
            CALL ABOR1 ('BEHAVIOUR NOT DEFINED FOR VORTICITY NOT IN JB: 1')
          ENDIF
        ELSEIF (IOFF == NANEBZ) THEN
          IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
            ZANE(JK,JLEV+IOFF) =&
             & 0.20_JPRB*(ZREDUC*JB_STRUCT%FCEMN%Z(JLEV))**2&
             & +0.80_JPRB*2.0_JPRB*ZANE(JK,JLEV+NANEBVO)&
             & *( YRGSGEOM_NB%GEMU(JKGLO-1+JK)&
             & *JB_STRUCT%FCEMN%Z(JLEV)&
             & /JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJBVO) )**2  
          ELSE
            CALL ABOR1 ('BEHAVIOUR NOT DEFINED FOR VORTICITY NOT IN JB: 2')
          ENDIF
        ELSEIF (IOFF == NANEBT) THEN
          IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
            ZANE(JK,JLEV+IOFF) =&
             & 0.20_JPRB*(ZREDUC*JB_STRUCT%FCEMN%T(JLEV))**2&
             & +0.80_JPRB*2.0_JPRB*ZANE(JK,JLEV+NANEBVO)&
             & *( YRGSGEOM_NB%GEMU(JKGLO-1+JK)&
             & *JB_STRUCT%FCEMN%T(JLEV)&
             & /JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJBVO) )**2  
          ELSE
            CALL ABOR1 ('BEHAVIOUR NOT DEFINED FOR VORTICITY NOT IN JB: 3')
          ENDIF
        ELSEIF (IOFF == NANEBVO) THEN
          CONTINUE
        ELSEIF (IOFF == NANEBQ) THEN
          CONTINUE
        ELSEIF (IOFF == NANEBO3) THEN
! Something is needed here if we are going to cycle O3-errors sensibly
! in the case of NBGVECS=0. (=not randomization).
! The zane computed here should reflect total o3 (bal+unbal), to be inflated
! in estsig, and then used in BGQC-checks in subsequent screening.
          CONTINUE
        ELSE
          CONTINUE
        ENDIF
      ENDDO
    ENDDO
    IF (IOFF == NANEBSP) THEN
      DO JK=ISTC,IENDC
        ZANE(JK,1+IOFF)=ZANE(JK,NFLEVG+NANEBZ)&
         & *(JB_STRUCT%FCEMN%PS/JB_STRUCT%FCEMN%Z(NFLEVG))**2  
      ENDDO
    ENDIF
  ENDDO
  CALL SC2WRG(YDGEOMETRY%YRDIM,ANEBUF,JKGLO,ISTC,IENDC,ZANE)
ENDDO MESSP_LOOP

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESTSIGA',1,ZHOOK_HANDLE)
END SUBROUTINE ESTSIGA
