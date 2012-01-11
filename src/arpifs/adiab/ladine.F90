SUBROUTINE LADINE(KSTART,KPROF,&
 & KASLB1,KPROMA,KFLDN,KFLDX,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PGNORDL,PGNORDM,PINDX,PINDY,&
 & PURL0,PVRL0,PURL,PVRL,&
 & PUL0,PVL0,PCL0,PUL9,PVL9,PCL9,&
 & PUSI,PVSI,&
 & PUT1,PVT1,PSPT1 )  

!**** *LADINE* - semi-LAgrangian scheme:
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).
!                2D Shallow water.

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point M and origin point O.
!           Does interpolations at O.
!           Computes lagrangian trends.

!**   Interface.
!     ----------
!        *CALL* *LADINE(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PGNORDM - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PURL0   - U-wind, to be interpolated.
!          PVRL0   - V-wind, to be interpolated.
!          PURL    - U-wind for research of medium point.
!          PVRL    - V-wind for research of medium point.
!          PUL0    - Quantity to interpolate linearly at O in the
!                    U-wind equation if NWLAG=3.
!          PVL0    - Quantity to interpolate linearly at O in the
!                    V-wind equation if NWLAG=3.
!          PCL0    - Quantity to interpolate linearly at O in the
!                    continuity equation if NVLAG=3.
!          PUL9    - Quantity to interpolate at O in the U-wind equation.
!          PVL9    - Quantity to interpolate at O in the V-wind equation.
!          PCL9    - Quantity to interpolate at O in the continuity equation.
!          PUSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the U-wind equation.
!          PVSI    - Part of the t semi-implicit term evaluated at the
!                    final point in the V-wind equation.

!        INPUT AND OUTPUT:
!          PUT1    - t+dt U-wind.
!          PVT1    - t+dt V-wind.
!          PSPT1   - t+dt equivalent height.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine LAG2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD
!        Original : FEBRUARY 1992

!     Modifications.
!     --------------
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   J. Masek  30-Jun-2008  Dataflow for new SLHD interpolators.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad (Jan 2011): LARCHE2 instead of LARCHE; remove LRPLANE features.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,& 
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGSAH   ,NDGENH
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRPLANE
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,NITMP    ,&
 & VMAX1    ,VMAX2    ,LADVF    ,LQMHW    ,&
 & LQMHP    ,LSETTLST ,L2TLFF   ,LELTRA
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI
USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,RMUCEN   ,RLOCEN   ,&
 & RSTRET   ,R4JP     ,RC2P1    ,RC2M1
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 

!     ------------------------------------------------------------------

! - trigonometric arrays.
REAL(KIND=JPRB) :: ZSINCO(KPROMA)
REAL(KIND=JPRB) :: ZCOSCO(KPROMA)
REAL(KIND=JPRB) :: ZSINLA(KPROMA)
REAL(KIND=JPRB) :: ZCOPHI(KPROMA)
REAL(KIND=JPRB) :: ZP    (KPROMA)
REAL(KIND=JPRB) :: ZQ    (KPROMA)
REAL(KIND=JPRB) :: ZR    (KPROMA)
REAL(KIND=JPRB) :: ZS    (KPROMA)
! - interpolated quantities arrays.
REAL(KIND=JPRB) :: ZU9(KPROMA)
REAL(KIND=JPRB) :: ZV9(KPROMA)
REAL(KIND=JPRB) :: ZC9(KPROMA)
REAL(KIND=JPRB) :: ZZUZ9(KPROMA)         ! To allow L2TLFF option
REAL(KIND=JPRB) :: ZZVZ9(KPROMA)         ! To allow L2TLFF option
! - geographical parameters.
REAL(KIND=JPRB) :: ZLON(KPROMA)
REAL(KIND=JPRB) :: ZLAT(KPROMA)
REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)

INTEGER(KIND=JPIM) :: IGLGLO, JGL, JROF

LOGICAL :: LLSETTLST

REAL(KIND=JPRB) :: ZCOPH, ZDEPI, &
 & ZDSTRET, ZPHI, ZPIS2, ZPP, ZPP1, ZPP9, ZQQ, &
 & ZQQ1, ZQQ9, ZSINX, ZUT1, ZVT1  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lacone.intfb.h"
#include "lainor2.intfb.h"
#include "larche2.intfb.h"
#include "larmes2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LADINE',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

ZDEPI  =2.0_JPRB*RPI
ZPIS2  =0.5_JPRB*RPI

ZDSTRET=2.0_JPRB*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

DO JGL=MAX(NDGSAH,LBOUND(NSLOFF,1)),MIN(NDGENH,UBOUND(NSLOFF,1))
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)
IF (LRPLANE) THEN
  CALL ABOR1('LADINE: ELARMES2 NOT YET CODED ')
ELSE
  CALL LARMES2(KASLB1,KPROMA,KSTART,KPROF,NDGSAH,NDGENH,&
   & KFLDN,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
   & NULOUT,ISTALAT,&
   & NVLAG,NWLAG,NITMP,VMAX1,VMAX2,&
   & LRPLANE,LLSETTLST,LELTRA,&
   & PURL0,PVRL0,PURL,PVRL,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
   & RDTSA,RDTS62,RDTS22,&
   & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PGNORDL,PGNORDM,&
   & ZLON,ZLAT,&
   & ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,&
   & ZR,ZS)  
ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

CALL LAINOR2(KASLB1,KPROMA,KSTART,KPROF,NDGSAH,NDGENH,KFLDN,KFLDX,&
 & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & ISTALAT,&
 & NVLAG,NWLAG,&
 & LRPLANE,LQMHW,LQMHP,&
 & PUL9,PVL9,PCL9,PUL0,PVL0,PCL0,&
 & PINDX,PINDY,&
 & NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2,&
 & RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,&
 & ZLON,ZLAT,&
 & ZP,ZQ,&
 & ZU9,ZV9,ZC9,&
 & ZZUZ9,ZZVZ9)  

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF LAGRANGIAN TRENDS.
!              ---------------------------------

!*       4.1   MOMENTUM EQUATION.

DO JROF=KSTART,KPROF
  ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
  ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
  PUT1(JROF) = PUT1(JROF) + ZPP*ZU9(JROF) + ZQQ*ZV9(JROF)
  PVT1(JROF) = PVT1(JROF) - ZQQ*ZU9(JROF) + ZPP*ZV9(JROF)
ENDDO

IF (LADVF) THEN

  IF (LRPLANE) THEN
    ! not implemented in the 2D model.
  ELSE
    CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,&
     & RA,RPI,ZLON,ZLAT,ZU9,ZV9)  
  ENDIF

  DO JROF=KSTART,KPROF
    ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
    ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
    PUT1(JROF) = PUT1(JROF) + ZPP*ZU9(JROF) + ZQQ*ZV9(JROF)
    PVT1(JROF) = PVT1(JROF) - ZQQ*ZU9(JROF) + ZPP*ZV9(JROF)
  ENDDO

ENDIF

!     Refined treatment of Coriolis term in 2TL scheme (or in 3TL scheme).
!     Works for the following configurations:
!      - 3TL SL scheme, LADVF=.T. or 2TL SL scheme, LADVF=.T.
!      - RW2TLFF=1.
!     Contrary to the 3D model where (PUSI, PVSI) are already substracted
!      in the not lagged calculations (because of t+dt physics), (PUSI,PVSI)
!      has to be substracted here.

IF (L2TLFF) THEN

  IF (LRPLANE) THEN
    ! not implemented in the 2D model.
  ELSE

    ! * compute new origin point:
    DO JROF=KSTART,KPROF
      ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
      ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
      ZPP9=ZP(JROF)
      ZQQ9=ZQ(JROF)
      ZPP1=PGNORDM(JROF)
      ZQQ1=-PGNORDL(JROF)
      ! * new estimate of trajectory wind:
      ZUT1=0.5_JPRB*(&
       & ZPP1*(PUT1(JROF)-PUSI(JROF))+ZQQ1*(PVT1(JROF)-PVSI(JROF))&
       & +ZPP9*ZZUZ9(JROF)+ZQQ9*ZZVZ9(JROF))  
      ZVT1=0.5_JPRB*(&
       & -ZQQ1*(PUT1(JROF)-PUSI(JROF))+ZPP1*(PVT1(JROF)-PVSI(JROF))&
       & -ZQQ9*ZZUZ9(JROF)+ZPP9*ZZVZ9(JROF))  
      ! * subtract old estimate of advected Coriolis term:
      PUT1(JROF)=PUT1(JROF)-ZPP*ZU9(JROF)-ZQQ*ZV9(JROF)
      PVT1(JROF)=PVT1(JROF)+ZQQ*ZU9(JROF)-ZPP*ZV9(JROF)
      ! * compute new origin point:
      ZPHI=0.5_JPRB*RTDT*SQRT(ZUT1*ZUT1+ZVT1*ZVT1)/RA
      ZCOPH=1.0_JPRB-0.5_JPRB*ZPHI*ZPHI
      ZSINX=ZCOPH*RTDT*(1.0_JPRB-ZPHI*ZPHI/6.0_JPRB)/RA
      ZSINLA(JROF)=PGEMU(JROF)*(2.0_JPRB*ZCOPH*ZCOPH-1.0_JPRB)&
       & -ZVT1*PGSQM2(JROF)*ZSINX  
      ZCOSCO(JROF)=PGSQM2(JROF)*(2.0_JPRB*ZCOPH*ZCOPH-1.0_JPRB)&
       & +ZVT1*PGEMU(JROF)*ZSINX  
      ZSINCO(JROF)=-ZUT1*ZSINX
      ZCOPHI(JROF)=2.0_JPRB*ZCOPH*ZCOPH-1.0_JPRB
    ENDDO
    ! * compute rotation matrix and Coriolis term at the new origin point.
    CALL LARCHE2(KPROMA,KSTART,KPROF,NSTTYP,ZDSTRET,RC2M1,RC2P1,&
     & RPI,ZDEPI,RLOCEN,RMUCEN,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,&
     & PGESLO,ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,1,ZLON,ZLAT,ZP,ZQ)  
    CALL LACONE(KPROMA,KSTART,KPROF,1,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,&
     & RA,RPI,ZLON,ZLAT,ZU9,ZV9)  
    ! * add new estimate of advected Coriolis term:
    DO JROF=KSTART,KPROF
      ZPP=ZP(JROF)*PGNORDM(JROF)-ZQ(JROF)*PGNORDL(JROF)
      ZQQ=ZQ(JROF)*PGNORDM(JROF)+ZP(JROF)*PGNORDL(JROF)
      PUT1(JROF) = PUT1(JROF) + ZPP*ZU9(JROF) + ZQQ*ZV9(JROF)
      PVT1(JROF) = PVT1(JROF) - ZQQ*ZU9(JROF) + ZPP*ZV9(JROF)
    ENDDO

  ENDIF

ENDIF

!*       4.2   CONTINUITY EQUATION.

DO JROF=KSTART,KPROF
  PSPT1(JROF)=PSPT1(JROF)+ZC9(JROF)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LADINE',1,ZHOOK_HANDLE)
END SUBROUTINE LADINE
