SUBROUTINE LARMESAD(YDGEOMETRY,KSTGLO,KST,KPROF,YDSL,KSTABUF,PB1,PB15,PB2,&
 & PINC,KINC,KDIM1,KDIM2,&
 & PLSDEPI,YDGSGEOM,YDCSGEOM,&
 & PSCO,PLEV,PCCO,KL0,KLOCK,&
 & PSCO5,PLEV5,PCCO5,PUF5,PVF5,PLSCAW5)  

!**** *LARMESAD - semi-LAgrangian scheme:  (adjoint version)
!                Research of the origin point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the origin point "O" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.

!**   Interface.
!     ----------
!        *CALL* *LARMESAD(...)

!        Explicit arguments :
!        --------------------

!          KSTGLO   - global offset into nproma buffer.
!          KST      - first element of arrays where computations are performed.
!          KPROF    - depth of work.
!          YDSL     - SL_STRUCT definition
!          KSTABUF  - for a latitude IGL, KSTABUF(IGL) is the
!                     address of the element corresponding to
!                     (ILON=1,IGL) in the NPROMA arrays.
!          PB1      - SLBUF1-buffer for interpolations.
!          PB15     - SLBUF1-buffer for interpolations (trajectory).
!          PB2      - SLBUF2-buf to communicate info from non lag. to lag. dyn.
!          KDIM1,KDIM2 - dimensions of KINC, PINC
!          KINC     - addresses of interpolation increments in global buffer
!          PINC     - interpolation increments to global buffer (vector only)
!          PLSDEPI  - (Number of points by latitude) / (2 * PI) .
!          YDGSGEOM - grid point geometry.
!          YDCSGEOM - computational sphere geometry.
!          PSCO     - information about geographic position of interpol. point.
!          PLEV     - vertical coordinate of the interpolation point.
!          PCCO     - information about comput. space position of interpol. point.
!          KL0      - index of the four western points
!                     of the 16 points interpolation grid.
!          KLOCK    - ??? (used for OpenMP purposes).

!        TRAJECTORY:
!          PSCO5    - cf. PSCO                                       (in)
!          PLEV5    - cf. PLEV                                       (in)
!          PCCO5    - cf. PCCO                                       (in)
!          PUF5     - interpolated U-wind.                           (in)
!          PVF5     - interpolated V-wind.                           (in)
!          PLSCAW5  - cf. PLSCAW                                     (in)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINAAD.
!        Is called by LAPINEAAD (3D model)

!     Reference.
!     ----------

!     Author.
!     -------
!      C. Temperton (ECMWF)
!      Original : 99/10/11

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 03-04-14 by D. Salmond FIX for event logic
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 05-01-11 by C. Temperton: streamlining.
!      Modified 05-02-02 by C. Temperton: transfer computations from
!                               end of LAIDEPAD to start of LARMESAD.
!      Modified 06-09-04 by F. Vana: Bugfix of vertical bounding when
!                                    LSETTLS=LELTRA=.F.
!      Modified 08-Jan-2007 by F. Vana: - IDEP (used only in LAM)
!                                       - moving LRPLANE code to ELARMES
!      Modified 14-Aug-2008 by F. Vana: update of arguments for LARCINAAD
!      K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!      F. Vana :     11-Dec-2008 OpenMP for vector platforms
!      K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!      K. Yessad (Nov 2009): keep LLO.OR.LELTRA=T only.
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!      F. Vana 13-feb-2014  Updated variables for LARCINAAD
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMDYNA   , ONLY : LELTRA
USE YOMDYN    , ONLY : YRDYN
USE YOMVERT   , ONLY : YRVETA
USE YOMCSGEOM , ONLY : TCSGEOM
USE YOMGSGEOM , ONLY : TGSGEOM
USE YOMRIP    , ONLY : YRRIP
USE PTRSLB1   , ONLY : YRPTRSLB1
USE PTRSLB2   , ONLY : YRPTRSLB2
USE PTRSLB15  , ONLY : YRPTRSLB15
USE EINT_MOD  , ONLY : SL_STRUCT
USE INTDYNSL_MOD, ONLY : YYTCCO, YYTSCO, YYTRSCAW, YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(YDSL%NDGSAH:YDSL%NDGENH)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(YDSL%NASLB1,YRPTRSLB15%NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2
INTEGER(KIND=JPIM),INTENT(INOUT) :: KINC(KDIM1,KDIM2,YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PINC(KDIM1,KDIM2,YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(YDSL%NDGSAH:YDSL%NDGENH)
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTCCO%NDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3,YRDYN%NITMP)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTSCO%NDIM,YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTCCO%NDIM,YRDYN%NITMP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YRDYN%NITMP-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YRDYN%NITMP-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTLSCAW%NDIM,YRDYN%NITMP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IROT, ITIP, JITER, JLEV, JROF, IINC

LOGICAL :: LLO
LOGICAL :: LLSLHD,LLSLHDQUAD,LLSLHD_OLD
LOGICAL :: LLOCK_UP

REAL(KIND=JPRB) :: ZDTS22, ZDTS62, ZDTSA, ZINT,&
 & ZLEVO, ZLEVO5, ZNOR2, ZPU, ZPV, ZSPHSV,&
 & ZVETAON, ZVETAOX, ZNOR25, ZSPHSV5, ZPU5, ZPV5

REAL(KIND=JPRB) :: ZUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB) :: ZRSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRSCAW%NDIM)

! unused arguments to LARCINAAD (they can be passed to LAPINEAAD
!  but there's no reason for it, as only the linear interpolation
!  is concerned at this stage)
! a) input arrays
REAL(KIND=JPRB) :: ZUN_KAPPA5(1),ZUN_KAPPAT5(1)
! b) input/output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_KAPPA(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZUN_KAPPAT(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinaad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMESAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & NITMP=>YRDYN%NITMP, NVSEPC=>YRDYN%NVSEPC, NVSEPL=>YRDYN%NVSEPL, &
 & VETAON=>YRDYN%VETAON, VETAOX=>YRDYN%VETAOX, &
 & MSLB1UR0=>YRPTRSLB1%MSLB1UR0, MSLB1VR0=>YRPTRSLB1%MSLB1VR0, &
 & MSLB1WR0=>YRPTRSLB1%MSLB1WR0, NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB1UR05=>YRPTRSLB15%MSLB1UR05, MSLB1VR05=>YRPTRSLB15%MSLB1VR05, &
 & MSLB1WR05=>YRPTRSLB15%MSLB1WR05, NFLDSLB15=>YRPTRSLB15%NFLDSLB15, &
 & MSLB2URL=>YRPTRSLB2%MSLB2URL, MSLB2URL5=>YRPTRSLB2%MSLB2URL5, &
 & MSLB2VRL=>YRPTRSLB2%MSLB2VRL, MSLB2VRL5=>YRPTRSLB2%MSLB2VRL5, &
 & MSLB2WRL=>YRPTRSLB2%MSLB2WRL, NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & RDTS22=>YRRIP%RDTS22, RDTS62=>YRRIP%RDTS62, RDTSA=>YRRIP%RDTSA, &
 & RTDT=>YRRIP%RTDT)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.2   Miscellaneous preliminary initialisations.

! in practical LLO.OR.LELTRA is now always T
LLO=.NOT.LELTRA

IF(LLO.OR.LELTRA) THEN
  ZDTS22=RDTS22*4
  ZDTSA=RDTSA*2
  ZDTS62=RDTS62*4
ELSE
  CALL ABOR1(' LARMESAD: LLO.OR.LELTRA=F no longer supported')
ENDIF

ZVETAON=(1.0_JPRB-VETAON)*YRVETA%VETAH(0)+VETAON*YRVETA%VETAF(1)
ZVETAOX=(1.0_JPRB-VETAOX)*YRVETA%VETAH(NFLEVG)+VETAOX*YRVETA%VETAF(NFLEVG)

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.
LLSLHD_OLD =.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.       (Adjoint)
!              -----------

DO JITER=NITMP,1,-1

  !*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT "O".

  IF(JITER /= NITMP) THEN
    LLOCK_UP=(JITER == 1)

    IROT=1
    ITIP=1

    ! Compute number of updates for LARCINAAD:
    ! 3D-linear interpolations, 8 each :
    IINC=24

    CALL LARCINAAD(YDGEOMETRY,IINC,KSTGLO,KST,KPROF,YDSL, &
     & KSTABUF,LLSLHD,LLSLHDQUAD,LLSLHD_OLD,ITIP,IROT,.FALSE.,LLOCK_UP,PLSDEPI,&
     & YDGSGEOM,YDCSGEOM,&
     & PSCO,PLEV,PSCO5(1,1,1,JITER),PLEV5(1,1,JITER),&
     & ZUN_KAPPA,ZUN_KAPPA5,ZUN_KAPPAT,ZUN_KAPPAT5,&
     & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
     & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
     & NVSEPC,NVSEPL,KLOCK,&
     & PINC(1,1,JITER),KINC(1,1,JITER),KDIM1,KDIM2,&
     & PCCO,ZUF,ZVF,ZWF,PCCO5(1,1,1,JITER),&
     & KL0(1,1,0,JITER),ZLSCAW,ZRSCAW,PLSCAW5(1,1,1,JITER))

  ENDIF

  !*       2.1   DETERMINATION OF THE ORIGIN POINT "O".

  ! Computation of the norm of the real "(a/rs)*wind" vector.
  ! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
  ! then computation of the coordinates of the origin point "O".

  IF (JITER == 1) THEN

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! computations on horizontal plans.

        ZNOR25=( PB2(JROF,MSLB2URL5+JLEV-1)*PB2(JROF,MSLB2URL5+JLEV-1)&
         & +PB2(JROF,MSLB2VRL5+JLEV-1)*PB2(JROF,MSLB2VRL5+JLEV-1) )  
        ZSPHSV5=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)

        ZSPHSV=-( PB2(JROF,MSLB2URL5+JLEV-1)*YDGSGEOM%GNORDM(JROF)&
         & -PB2(JROF,MSLB2VRL5+JLEV-1)*YDGSGEOM%GNORDL(JROF) )*PSCO(JROF,JLEV,YYTSCO%M_SINCO)  
        PB2(JROF,MSLB2URL+JLEV-1)=PB2(JROF,MSLB2URL+JLEV-1)&
         & -ZSPHSV5*YDGSGEOM%GNORDM(JROF)*PSCO(JROF,JLEV,YYTSCO%M_SINCO)  
        PB2(JROF,MSLB2VRL+JLEV-1)=PB2(JROF,MSLB2VRL+JLEV-1)&
         & +ZSPHSV5*YDGSGEOM%GNORDL(JROF)*PSCO(JROF,JLEV,YYTSCO%M_SINCO)  
        ZINT=YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YYTSCO%M_COSCO)
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=PSCO(JROF,JLEV,YYTSCO%M_COPHI)&
         & +YDGSGEOM%GSQM2(JROF)*PSCO(JROF,JLEV,YYTSCO%M_COSCO)  
        ZINT=ZINT-YDGSGEOM%GSQM2(JROF)*PSCO(JROF,JLEV,YYTSCO%M_SINLA)
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=PSCO(JROF,JLEV,YYTSCO%M_COPHI)&
         & +YDGSGEOM%GEMU(JROF)* PSCO(JROF,JLEV,YYTSCO%M_SINLA)  
        ZSPHSV=ZSPHSV+( PB2(JROF,MSLB2URL5+JLEV-1)*YDGSGEOM%GNORDL(JROF)&
         & +PB2(JROF,MSLB2VRL5+JLEV-1)*YDGSGEOM%GNORDM(JROF) )*ZINT  
        PB2(JROF,MSLB2URL+JLEV-1)=PB2(JROF,MSLB2URL+JLEV-1)&
         & +ZSPHSV5*YDGSGEOM%GNORDL(JROF)*ZINT
        PB2(JROF,MSLB2VRL+JLEV-1)=PB2(JROF,MSLB2VRL+JLEV-1)&
         & +ZSPHSV5*YDGSGEOM%GNORDM(JROF)*ZINT
        ZNOR2=-ZDTSA*ZDTS62*ZSPHSV
        ZNOR2=ZNOR2-ZDTS22*PSCO(JROF,JLEV,YYTSCO%M_COPHI)
        PB2(JROF,MSLB2URL+JLEV-1)=PB2(JROF,MSLB2URL+JLEV-1)&
         & +2.0_JPRB*PB2(JROF,MSLB2URL5+JLEV-1)*ZNOR2
        PB2(JROF,MSLB2VRL+JLEV-1)=PB2(JROF,MSLB2VRL+JLEV-1)&
         & +2.0_JPRB*PB2(JROF,MSLB2VRL5+JLEV-1)*ZNOR2
        PSCO(JROF,JLEV,YYTSCO%M_SINCO)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_COSCO)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_SINLA)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=0.0_JPRB

        ! computations on a vertical.

        IF(LLO.OR.LELTRA) THEN
          ZLEVO=PLEV(JROF,JLEV)
          ZLEVO5=PLEV5(JROF,JLEV,JITER)
        ENDIF

        ! Use of <=, >= is necessary here because PLEV5 has already been
        ! bounded!
        IF (ZLEVO5 <= ZVETAON) THEN
          ZLEVO=0.0_JPRB
        ELSEIF (ZLEVO5 >= ZVETAOX) THEN
          ZLEVO=0.0_JPRB
        ENDIF
        PB2(JROF,MSLB2WRL+JLEV-1)=PB2(JROF,MSLB2WRL+JLEV-1)-RTDT*ZLEVO
        PLEV(JROF,JLEV)=0.0_JPRB

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! ZPU,ZPV are the coordinates of VM in the local repere related to G.

        IF(LELTRA) THEN
          ZPU5= PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPV5=-PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
        ELSEIF(LLO) THEN
          ZPU5= 0.5_JPRB*(PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PB2(JROF,MSLB2URL5+JLEV-1)*YDGSGEOM%GNORDM(JROF)&
           & -PB2(JROF,MSLB2VRL5+JLEV-1)*YDGSGEOM%GNORDL(JROF))  
          ZPV5=0.5_JPRB*(-PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PB2(JROF,MSLB2URL5+JLEV-1)*YDGSGEOM%GNORDL(JROF)&
           & +PB2(JROF,MSLB2VRL5+JLEV-1)*YDGSGEOM%GNORDM(JROF))  
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        ZSPHSV5           =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)

        ZPU=-ZSPHSV5*PSCO(JROF,JLEV,YYTSCO%M_SINCO)
        ZSPHSV=-ZPU5*PSCO(JROF,JLEV,YYTSCO%M_SINCO)
        ZINT=YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YYTSCO%M_COSCO)
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=PSCO(JROF,JLEV,YYTSCO%M_COPHI)&
         & +YDGSGEOM%GSQM2(JROF)*PSCO(JROF,JLEV,YYTSCO%M_COSCO)  
        ZINT=ZINT-YDGSGEOM%GSQM2(JROF)*PSCO(JROF,JLEV,YYTSCO%M_SINLA)
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=PSCO(JROF,JLEV,YYTSCO%M_COPHI)&
         & +YDGSGEOM%GEMU(JROF)*PSCO(JROF,JLEV,YYTSCO%M_SINLA)  
        ZSPHSV=ZSPHSV+ZPV5*ZINT
        ZPV=ZSPHSV5*ZINT
        ZNOR2=-ZDTSA*ZDTS62*ZSPHSV-ZDTS22*PSCO(JROF,JLEV,YYTSCO%M_COPHI)
        ZPU=ZPU+2.0_JPRB*ZPU5*ZNOR2
        ZPV=ZPV+2.0_JPRB*ZPV5*ZNOR2
        IF(LELTRA) THEN
          PCCO(JROF,JLEV,YYTCCO%M_RQX)=PUF5(JROF,JLEV,JITER-1)*ZPU&
           & +PVF5(JROF,JLEV,JITER-1)*ZPV  
          PCCO(JROF,JLEV,YYTCCO%M_RQY)=PVF5(JROF,JLEV,JITER-1)*ZPU&
           & -PUF5(JROF,JLEV,JITER-1)*ZPV  
          ZUF(JROF,JLEV)=PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*ZPU&
           & -PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*ZPV  
          ZVF(JROF,JLEV)=PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*ZPU&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*ZPV  
        ELSEIF(LLO) THEN
          PCCO(JROF,JLEV,YYTCCO%M_RQX)=0.5_JPRB*(PUF5(JROF,JLEV,JITER-1)*ZPU&
           & +PVF5(JROF,JLEV,JITER-1)*ZPV)  
          PCCO(JROF,JLEV,YYTCCO%M_RQY)=0.5_JPRB*(PVF5(JROF,JLEV,JITER-1)*ZPU&
           & -PUF5(JROF,JLEV,JITER-1)*ZPV)  
          ZUF(JROF,JLEV)=0.5_JPRB*(PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*ZPU&
           & -PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*ZPV)  
          ZVF(JROF,JLEV)=0.5_JPRB*(PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*ZPU&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*ZPV)  
          PB2(JROF,MSLB2URL+JLEV-1)=PB2(JROF,MSLB2URL+JLEV-1)&
           & +0.5_JPRB*(YDGSGEOM%GNORDM(JROF)*ZPU+YDGSGEOM%GNORDL(JROF)*ZPV)  
          PB2(JROF,MSLB2VRL+JLEV-1)=PB2(JROF,MSLB2VRL+JLEV-1)&
           & +0.5_JPRB*(YDGSGEOM%GNORDM(JROF)*ZPV-YDGSGEOM%GNORDL(JROF)*ZPU)  
        ENDIF

        PSCO(JROF,JLEV,YYTSCO%M_SINCO)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_COSCO)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_SINLA)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=0.0_JPRB

        ! computations on a vertical.

        IF(LLO.OR.LELTRA) THEN
          ZLEVO=PLEV(JROF,JLEV)
          ZLEVO5=PLEV5(JROF,JLEV,JITER)
        ENDIF

        ! Use of <=, >= is necessary here because PLEV5 has already been
        ! bounded!
        IF (ZLEVO5 <= ZVETAON) THEN
          ZLEVO=0.0_JPRB
        ELSEIF (ZLEVO5 >= ZVETAOX) THEN
          ZLEVO=0.0_JPRB
        ENDIF
        ZWF(JROF,JLEV)=-RTDT*ZLEVO
        IF (LLO) THEN
          PB2(JROF,MSLB2WRL+JLEV-1)=PB2(JROF,MSLB2WRL+JLEV-1)&
           & +0.5_JPRB*ZWF(JROF,JLEV)
          ZWF(JROF,JLEV)=0.5_JPRB*ZWF(JROF,JLEV)
        ENDIF
        PLEV(JROF,JLEV)=0.0_JPRB

      ENDDO
    ENDDO

  ENDIF

ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARMESAD',1,ZHOOK_HANDLE)
END SUBROUTINE LARMESAD
