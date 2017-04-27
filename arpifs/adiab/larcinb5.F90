SUBROUTINE LARCINB5(&
 ! --- INPUT ---------------------------------------------------
 & YDGEOMETRY,YDML_DYN,KST,KPROF,KASLB1,KL0,PLSCAW5,PRSCAW5,PB15,&
 ! --- OUTPUT --------------------------------------------------
 & PUF,PVF,PUFZ,PVFZ)

!**** *LARCINB5    -  semi-LAgrangian scheme:(Interpolation)
!      (Stripped-down version of LARCINB, used by SL adjoint)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINB5(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST     - first element where computations are performed.
!          KPROF   - depth of work.
!          KASLB1  - horizontal dimension of SL fields
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PLSCAW5 - linear weights (distances) for interpolations.
!          PRSCAW5 - non-linear weights for interpolations.
!          PB15    - "SLBUF1" buffer for interpolations (trajectory).

!        OUTPUT:
!          PUF     - Interpolated quantity at O in the U-wind eqn.
!          PVF     - Interpolated quantity at O in the V-wind eqn.
!          PUFZ    - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ    - Interpolated V-wind at O for L2TLFF=.T. option.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      D. SALMOND, from LARCINB.
!      Original : DEC 2003.

!     Modifications.
!     --------------
!     11-Jan-2005 C. Temperton  Streamlining.
!     30-Jun-2008 J. Masek      New dataflow for modified LAITRI.
!     14-Aug-2008 F. Vana       Weights driven interpolation
!     K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!     K. Yessad Nov 2008: interpolation routines: merge QM with not-QM version.
!     K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMDYNA            , ONLY : LSLHD_W

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(KASLB1,YDML_DYN%YRPTRSLB15%NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "laitli.intfb.h"
#include "laitri.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINB5',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDPTRSLB15=>YDML_DYN%YRPTRSLB15, &
 & YDTLSCAW=>YDML_DYN%YYTLSCAW,YDTRSCAW=>YDML_DYN%YYTRSCAW)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & MSLB1U05=>YDPTRSLB15%MSLB1U05, MSLB1U95=>YDPTRSLB15%MSLB1U95, &
 & MSLB1V05=>YDPTRSLB15%MSLB1V05, MSLB1V95=>YDPTRSLB15%MSLB1V95, &
 & NFLDSLB15=>YDPTRSLB15%NFLDSLB15)
!     ------------------------------------------------------------------

!*       6.    ORIGIN POINT INTERPOLATIONS FOR U AND V.
!              ----------------------------------------

!  (U and V only; used in adjoint of semi-Lagrangian. Assumes NWLAG=3,
!  weights driven cubic and linear interpolations)

IF (LSLHD_W) THEN
  CALL LAITRI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,0, &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLASLD(1)), &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLOSLD(1)),&
   & KL0,PRSCAW5(1,1,YDTRSCAW%M_WVINTWSLD), &
   & PB15(1,MSLB1U95),PUF)
  CALL LAITRI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,0, &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLASLD(1)), &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLOSLD(1)),&
   & KL0,PRSCAW5(1,1,YDTRSCAW%M_WVINTWSLD), &
   & PB15(1,MSLB1V95),PVF)
ELSE
  CALL LAITRI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,0, &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLA(1)), &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLO(1)),&
   & KL0,PRSCAW5(1,1,YDTRSCAW%M_WVINTW), &
   & PB15(1,MSLB1U95),PUF)
  CALL LAITRI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,0, &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PRSCAW5(1,1,YDTRSCAW%M_WCLA(1)), &
   & PLSCAW5(1,1,YDTLSCAW%M_WDLO),PRSCAW5(1,1,YDTRSCAW%M_WCLO(1)),&
   & KL0,PRSCAW5(1,1,YDTRSCAW%M_WVINTW), &
   & PB15(1,MSLB1V95),PVF)
ENDIF
! * Save PUF,PVF in case of refined treatment of
!   Coriolis term and lagged physics in 2TL scheme:
PUFZ(KST:KPROF,1:NFLEVG)=PUF(KST:KPROF,1:NFLEVG)
PVFZ(KST:KPROF,1:NFLEVG)=PVF(KST:KPROF,1:NFLEVG)
CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PLSCAW5(1,1,YDTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW5(1,1,YDTLSCAW%M_WDVER),&
 & PB15(1,MSLB1U05),ZUF)  
CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
 & PLSCAW5(1,1,YDTLSCAW%M_WDLAT),PLSCAW5(1,1,YDTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW5(1,1,YDTLSCAW%M_WDVER),&
 & PB15(1,MSLB1V05),ZVF)  
DO JLEV=1,NFLEVG
  DO JROF=KST,KPROF
    PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
    PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARCINB5',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINB5
