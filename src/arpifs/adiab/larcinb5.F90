SUBROUTINE LARCINB5(&
 ! --- INPUT ---------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & KL0,KLH0,PDLO,PCLO,PCLOSLD,&
 & PDLAT,PCLA,PCLASLD,PDVER,PVINTW,PVINTWSLD,&
 & PUSL,PVSL,PUSL2,PVSL2,&
 ! --- OUTPUT --------------------------------------------------
 & PLON,PLAT,&
 & PUF,PVF,PUFZ,PVFZ,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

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
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical lat. of the stretching pole.
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO    - weights for horizontal cubic interpolations in longitude
!                    (latitude rows 1, 2)
!          PCLOSLD - idem for SLHD case
!          PDLAT   - distance for horizontal linear interpolations in latitude
!          PCLA    - weights for horizontal cubic interpolations in latitude
!          PCLASLD - idem for SLHD case
!          PDVER     - distance for vertical linear interpolation
!          PVINTW  - weights for cubic vertical interpolation
!          PVINTWSLD - idem for SLHD case
!          PUSL    - Quantity to interpolate at O in U-wind eqn.
!          PVSL    - Quantity to interpolate at O in V-wind eqn.
!          PUSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.

!        OUTPUT:
!          PUF     - Interpolated quantity at O in the U-wind eqn.
!          PVF     - Interpolated quantity at O in the V-wind eqn.
!          PUFZ    - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ    - Interpolated V-wind at O for L2TLFF=.T. option.

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAPINEAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        D. SALMOND, from LARCINB.

!     Modifications.
!     --------------
!        Original : DEC 2003.
!        Modifications:
!     11-Jan-2005 C. Temperton  Streamlining.
!     30-Jun-2008 J. Masek      New dataflow for modified LAITRI.
!     14-Aug-2008 F. Vana       Weights driven interpolation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYNA   ,ONLY : LSLHD_W

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLASLD(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWSLD(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(KPROMA,KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZUF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF     (KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitli.intfb.h"
#include "laitri.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINB5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINB5') CALL ABOR1('LARCINB5: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       6.    ORIGIN POINT INTERPOLATIONS FOR U AND V.
!              ----------------------------------------

!  (U and V only; used in adjoint of semi-Lagrangian. Assumes NWLAG=3,
!  weights driven cubic and linear interpolations)

IF (LSLHD_W) THEN
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV, &
   & KFLDN,KFLDX, &
   & PDLAT,PCLASLD,PDLO,PCLOSLD,KL0(1,1,0),PVINTWSLD, &
   & PUSL,PUF)
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV, &
   & KFLDN,KFLDX, &
   & PDLAT,PCLASLD,PDLO,PCLOSLD,KL0(1,1,0),PVINTWSLD, &
   & PVSL,PVF)
ELSE
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV, &
   & KFLDN,KFLDX, &
   & PDLAT,PCLA,PDLO,PCLO,KL0(1,1,0),PVINTW, &
   & PUSL,PUF)
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV, &
   & KFLDN,KFLDX, &
   & PDLAT,PCLA,PDLO,PCLO,KL0(1,1,0),PVINTW, &
   & PVSL,PVF)
ENDIF
! * Save PUF,PVF in case of refined treatment of
!   Coriolis term and lagged physics in 2TL scheme:
PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
 & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
 & PUSL2,ZUF)  
CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
 & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
 & PVSL2,ZVF)  
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
    PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINB5',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINB5
