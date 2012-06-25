SUBROUTINE LAPINEA( &
 ! --- INPUT ------------------------------------------------------------------
 & KST,KPROF,&
 & PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,PGNORDL,PGNORDM,PINDX,PINDY,&
 & PB1,PB2, &
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & KVSEPC,KVSEPL,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PCCO,PUF,PVF,KL0,KLH0,PLSCAW,PRSCAW,KL0H,PLSCAWH,PRSCAWH,PSCO,PGFLT1)

!**** *LAPINEA* - semi-LAgrangian scheme(Trajectory):
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the semi-Lagrangian trajectory. 
!           Computes the weights ready for interpolations at origin point.

!**   Interface.
!     ----------
!        *CALL* *LAPINEA(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KST     - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the vector directed towards the true North pole.
!          PGNORDM - meridian component of the vector directed towards the true North pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PB1     - SLBUF1-buffer for interpolations.
!          PB2     - SLBUF2-buf to communicate info from non lag. to lag. dyn.

!        INPUT AND OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint of cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:

!          PCCO      - information about comput. space position of interpol. point.
!          PUF,PVF   - U-comp and V-comp of "(a/rs)*wind" necessary to
!                      find the position of the origin point,
!                      in a local repere linked to computational sphere.
!          KL0       - index of the four western points
!                      of the 16 points interpolation grid.
!          KLH0      - second value of index of the four western points
!                      of the 16 points interpolation grid if needed.
!          PLSCAW    - linear weights (distances) for interpolations.
!          PRSCAW    - non-linear weights for interpolations.
!          KL0H      - half-level KL0
!          PLSCAWH   - linear weights (distances) for interpolations at half-levels.
!          PRSCAWH   - non-linear weights for interpolations at half-levels.
!          PSCO      - information about geographic position of interpol. point.
!          PGFLT1    - t+dt unified_treatment grid-point fields (for SL diagn.)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       See includes below.
!       Called by CALL_SL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine CPLGDY2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD
!        Original : JUNE 1991.

!     Modifications.
!     --------------
!   Modified 01-03-16 by M. Janousek: adaptation of on-demand s-L
!                                     commun. for plane geometry
!   Modified 01-06-26 by K. YESSAD:
!    - cleanings (remove useless variables),
!      update or correct some comments, especially in the context of the
!      introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!      are interpolated and no longer winds if lvercor=true).
!    - relaxation of thin layer hypothesis.
!    - restore options using Hermite vertical interpolations.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 2003-08-19 by F. Vana: SL diffusion.
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   M.Hortal      01-Dec-2003 Extra-fields coming from thwe dynamics
!   D.Salmond     22-Dec-2003 Karim's Larcin cleaning
!   A.Bogatchev   06-Oct-2004 Add PWRLA in call to ELARMES
!   A.Trojakova   17-Oct-2004 phasing CY29 (fix PLON,PLAT)
!   Modified 05-01-11 by C. Temperton: streamlining.
!   Modified 05-01-14 by C. Temperton: transfer computations from
!                                start of LAIDEP to end of LARMES.
!   ??-Nov-2004 F. Vana     3D spline interpolation
!   22-Mar-2005 K. Yessad and J. Vivoda  adapt LGWADV for spherical geom.
!   ??-May-2005 O. Spaniel  phasing al30
!   07-Sep-2005 K. Yessad   Now calls directly LARCINA and LARCINHA.
!   F.Vana  09-Jan-2007 new argument to LARCINA
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpol. in NH+LGWADV.
!   F. Vana   28-Aug-2007: removing 3D spline interpolation
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   30-Jun-2008 J. Masek    New dataflow for SLHD scheme.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   F. Vana 21-Feb-2011: Extended dimensions of weights for hor. turbulence
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,NDGUNG   ,&
 &                    NDGUXG   ,NDLUNG   ,NDLUXG   ,NFLEVG   ,NDGSAH   ,&
 &                    NDGENH   ,NRLEVX   ,NPROMA   ,NFLSA    ,NFLEN
USE YOMCT0   , ONLY : LRPLANE  ,LNHDYN   ,LPC_CHEAP
USE YOMDYNA  , ONLY : LGWADV   ,LSLHD    ,LSLHDQUAD,LNH_PDVD ,LSLDIA
USE YOMDYN   , ONLY : LSETTLST ,LELTRA   ,LADVF    ,NCURRENT_ITER, NSITER
USE YOMCVER  , ONLY : LVFE_GW
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : NLOENG
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RTDT
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NFLDSLB2
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF,NASLB1
USE YOMSEP   , ONLY : LFINDVSEP
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YSLDIA   ,YSLDIA_NL,NSLDIA   ,NSLDIAGP
USE PTRSLB2  , ONLY : MSLB2KAPPA,MSLB2KAPPAM, MSLB2KAPPAH
USE INTDYN_MOD,ONLY : YYTCCO   ,YYTSCO   ,YYTRSCAW,YYTRSCAWH,YYTLSCAWH,YYTLSCAW

!    -------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCCO(NPROMA,NFLEVG,YYTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(NPROMA,NFLEVG)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAW(NPROMA,NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAW(NPROMA,NFLEVG,YYTRSCAW%NDIM)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0H(NPROMA,0:NFLEVG-1,0:3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAWH(NPROMA,0:NFLEVG-1,YYTLSCAWH%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAWH(NPROMA,0:NFLEVG-1,YYTRSCAWH%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSCO(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILEV(NPROMA,NFLEVG)
INTEGER(KIND=JPIM) :: IGLGLO
INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ISTALAT(NDGSAH:NDGENH)
INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: JGL
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JGFL
INTEGER(KIND=JPIM) :: IDEP(NPROMA,NFLEVG)

LOGICAL :: LLSETTLST
LOGICAL :: LLINTV

REAL(KIND=JPRB) :: ZUF0(1), ZURL0(1), ZVF0(1)
REAL(KIND=JPRB) :: ZVRL0(1), ZWF0(1), ZWFSM(1), ZWRL0(1)

! SL diagnostics
REAL(KIND=JPRB) :: ZWF(NPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZDEPI                     ! Now only used by ELARMES
REAL(KIND=JPRB) :: ZGMDTX(NPROMA)
REAL(KIND=JPRB) :: ZGMDTY(NPROMA)
REAL(KIND=JPRB) :: ZLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLSDEPI(NDGSAH:NDGENH)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "elarmes.intfb.h"
#include "larcina.intfb.h"
#include "larcinha.intfb.h"
#include "larmes.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:
!              ---------------------------

! The following are now only used by ELARMES:
ZDEPI=2.0_JPRB*RPI

DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
   & MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF  
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

IHVI=0
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%CSLINT == 'LAIHVT      ' .OR. &
     & YGFLC(JGFL)%CSLINT == 'LAIHVTQM    ' .OR. &
     & YGFLC(JGFL)%CSLINT == 'LAIHVTQMH   ' ) THEN  
    IHVI=1
  ENDIF
ENDDO

IF(LRPLANE) THEN
  DO JROF = KST, KPROF
    ZGMDTX (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=0.5_JPRB*PGM(JROF)*RTDT/EDELY
  ENDDO
ENDIF

DO JGL=MAX(NDGSAH,LBOUND(NSLOFF,1)),MIN(NDGENH,UBOUND(NSLOFF,1))
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE SL TRAJECTORY.
!              ---------------------------------

LLSETTLST=LSETTLST.AND.(.NOT.LELTRA)

IF (LRPLANE) THEN

  CALL ELARMES(KST,KPROF,ISTALAT,LLSETTLST,PINDX,PINDY,ZGMDTX,ZGMDTY,PB1,PB2,&
   & ZLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & KVSEPC,KVSEPL,PSCO,ZLEV,PCCO,PUF,PVF,&
   & KL0,KLH0,ILEV,PLSCAW,PRSCAW)  

ELSE

  CALL LARMES(KST,KPROF,ISTALAT,LLSETTLST,PB1,PB2,&
   & ZLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,PGNORDL,PGNORDM,&
   & KVSEPC,KVSEPL,PSCO,ZLEV,PCCO,PUF,PVF,ZWF,&
   & KL0,KLH0,ILEV,PLSCAW,PRSCAW)

  ! diagnostics for semi-Lagrangian scheme
  IF( LSLDIA .AND. ( LPC_CHEAP.OR.(NCURRENT_ITER == NSITER) )) THEN
    DO JGFL=NSLDIAGP+1,NSLDIA
      IF (YSLDIA_NL(JGFL)%CNAME == 'UTRAJ           ') THEN
        PGFLT1(KST:KPROF,1:NFLEVG,YSLDIA(JGFL)%MP1)=PUF(KST:KPROF,1:NFLEVG)
      ENDIF
      IF (YSLDIA_NL(JGFL)%CNAME == 'VTRAJ           ') THEN     
        PGFLT1(KST:KPROF,1:NFLEVG,YSLDIA(JGFL)%MP1)=PVF(KST:KPROF,1:NFLEVG)
      ENDIF
      IF (YSLDIA_NL(JGFL)%CNAME == 'WTRAJ           ') THEN     
        PGFLT1(KST:KPROF,1:NFLEVG,YSLDIA(JGFL)%MP1)=ZWF(KST:KPROF,1:NFLEVG)
      ENDIF
      IF (YSLDIA_NL(JGFL)%CNAME == 'LAMBDA0         ') THEN
        DO JLEV=1,NFLEVG
          DO JROF=KST,KPROF     
            PGFLT1(JROF,JLEV,YSLDIA(JGFL)%MP1)=SIN(PCCO(JROF,JLEV,YYTCCO%M_RLON))
          ENDDO
        ENDDO
      ENDIF
      IF (YSLDIA_NL(JGFL)%CNAME == 'THETA0          ') THEN     
        DO JLEV=1,NFLEVG
          DO JROF=KST,KPROF     
            PGFLT1(JROF,JLEV,YSLDIA(JGFL)%MP1)=SIN(PCCO(JROF,JLEV,YYTCCO%M_RLAT))
          ENDDO
        ENDDO
      ENDIF
      IF (YSLDIA_NL(JGFL)%CNAME == 'ETA0            ') THEN  
        PGFLT1(KST:KPROF,1:NFLEVG,YSLDIA(JGFL)%MP1)=ZLEV(KST:KPROF,1:NFLEVG)
      ENDIF
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF WEIGHTS AND INDICES ARRAYS FOR INTERPOLATIONS.
!              -------------------------------------------------------------

!*       3.1   Full-level Quantities.
!              ---------------------

IROT=1
ITIP=2

LLINTV=.FALSE.

!  Warning: ZURL0,ZVRL0,ZWRL0,ZUF0,ZVF0,ZWF0,ZWFSM are not
!           used in this call to LARCINA.

CALL LARCINA(KST,KPROF,IHVI,ISTALAT,LFINDVSEP,LSLHD,LSLHDQUAD,LLINTV,&
 & ITIP,IROT,LRPLANE,ZLSDEPI,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PSCO,ZLEV,&
 & PB2(1,MSLB2KAPPA),PB2(1,MSLB2KAPPAM),PB2(1,MSLB2KAPPAH),ZURL0,ZVRL0,ZWRL0,&
 & KVSEPC,KVSEPL,PCCO,&
 & ZUF0,ZVF0,ZWF0,ZWFSM,&
 & KL0,KLH0,ILEV,PLSCAW,PRSCAW,IDEP)

IF (LRPLANE) THEN
! * Use PSCO (SINLA and COPHI) to transfer origin point coordinates to LAPINEB
!   for "2 Omega vectorial a k" recalculation.
  IF(LADVF) THEN
    PSCO(KST:KPROF,1:NFLEVG,YYTSCO%M_SINLA)=PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLON)
    PSCO(KST:KPROF,1:NFLEVG,YYTSCO%M_COPHI)=PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLAT)
  ENDIF
ENDIF

!*       3.2   Half-level Quantities.
!              ---------------------

IF (LNHDYN.AND.LNH_PDVD.AND.LGWADV.AND.(.NOT.LVFE_GW)) THEN

  IROT=0
  ITIP=2

  CALL LARCINHA(KST,KPROF,IHVI,ISTALAT,ITIP,IROT,ZLSDEPI,&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PSCO,ZLEV,PB2(1,MSLB2KAPPA),PB2(1,MSLB2KAPPAM),PB2(1,MSLB2KAPPAH),KL0H,PLSCAWH,PRSCAWH)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEA',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEA
