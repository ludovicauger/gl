SUBROUTINE GPSKAP(YDGEOMETRY,LDCOMPUTE_SKAP,KPROMA,KST,KEND,PXYB,PIN,POU)

!**** *GPSKAP* - Computes product S*Z or S_kap*Z in grid-point space.

!     Purpose.
!     --------
!     Computes product S*Z or S_kap*Z in grid-point space.
!     This is the non-linear counterpart of Sstar*Z=(Cpd/(Rd Tstar))*Tau*Z (using SITNU)
!     or Sstar_kap*Z (done in routine SISKAP).
!     It involves the calculation of a vertical integral belonging to the following family:
!      (1/Pi) int_(eta'=0 to eta'=eta) (dPi/deta') Z deta'

!**   Interface.
!     ----------
!        *CALL* *GPSKAP(...)

!        Explicit arguments :
!        --------------------

!         INPUT:
!          * YDGEOMETRY      : structure containing geometry
!          * LDCOMPUTE_SKAP  : T: compute S_kap*Z; F: compute S*Z
!          * KPROMA          : horizontal dimension
!          * KST             : start of work
!          * KEND            : end of work
!          * PXYB            : contains pressure depth, "delta", "alpha"
!          * PIN             : input data

!         OUTPUT:
!          * POU             : (S*PIN) or (S_kap*PIN)

!        Implicit arguments :  
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Karim YESSAD and Fabrice VOITUS
!      Original : July 2017

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCST       , ONLY : RD, RCPD
USE YOMCVER      , ONLY : LVERTFE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE INTDYN_MOD   , ONLY : YYTXYB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),            INTENT(IN)    :: YDGEOMETRY
LOGICAL,                   INTENT(IN)    :: LDCOMPUTE_SKAP
INTEGER(KIND=JPIM),        INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),        INTENT(IN)    :: KST
INTEGER(KIND=JPIM),        INTENT(IN)    :: KEND
REAL(KIND=JPRB),           INTENT(IN)    :: PXYB(KPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB),           INTENT(IN)    :: PIN(KPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),           INTENT(OUT)   :: POU(KPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: Z_VERINT(KPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIN(KPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZFAC
INTEGER(KIND=JPIM) :: JROF, JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPSKAP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

ZFAC=(RD/RCPD - 1.0_JPRB)

! * Compute (S*PIN) by a vertical integral.
IF (LVERTFE) THEN
  ZIN(KST:KEND,0)=0.0_JPRB
  ZIN(KST:KEND,NFLEVG+1)=0.0_JPRB
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZIN(JROF,JLEV)=PIN(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_DELP)*YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
    ENDDO
  ENDDO
  CALL VERDISINT(YDGEOMETRY%YRVFE,'ITOP','11',KPROMA,KST,KEND,NFLEVG,ZIN,Z_VERINT)

  ! note that LNPR*RDELP is exactly [1/Pi] at full levels in this case.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      POU(JROF,JLEV)=(PXYB(JROF,JLEV,YYTXYB%M_LNPR)*PXYB(JROF,JLEV,YYTXYB%M_RDELP))*Z_VERINT(JROF,JLEV-1)
    ENDDO
  ENDDO
ELSE
  Z_VERINT(KST:KEND,0)=0.0_JPRB
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      Z_VERINT(JROF,JLEV)=Z_VERINT(JROF,JLEV-1)+PXYB(JROF,JLEV,YYTXYB%M_DELP)*PIN(JROF,JLEV)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      POU(JROF,JLEV)=PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PIN(JROF,JLEV) &
       & + (PXYB(JROF,JLEV,YYTXYB%M_LNPR)*PXYB(JROF,JLEV,YYTXYB%M_RDELP))*Z_VERINT(JROF,JLEV-1)
    ENDDO
  ENDDO
ENDIF

! * Compute (S_kap*PIN) = I + (Rd/Cpd-1) * (S*PIN).
!   Remark: ideally, it would be better to use the moist value of R and Cp there.
!   But this routine is called from places where this moist value is not always easily available.
IF (LDCOMPUTE_SKAP) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      POU(JROF,JLEV)=PIN(JROF,JLEV)+ZFAC*POU(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPSKAP',1,ZHOOK_HANDLE)
END SUBROUTINE GPSKAP
