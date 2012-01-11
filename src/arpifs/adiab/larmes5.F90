SUBROUTINE LARMES5(KST,KPROF,KSTABUF,LDSETTLS,PB15,PB2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,PNORDL,PNORDM,&
 & PSCO5,PLEV5,PCCO5,PUF5,PVF5,KL0,KLH0,KLEV,PLSCAW5)  

!**** *LARMES5 - semi-LAgrangian scheme:
!                Research of the origin point on the Sphere.
!                Trajectory computation for TL/AD models.

!     Purpose.
!     --------

!      The computation of the location of the interpolation point of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!     (Repeat of computations in LARMES, but useful results are saved
!     at each iteration - used by adjoint of semi-Lagrangian scheme)

!**   Interface.
!     ----------
!        *CALL* *LARMES5(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST       - first element of arrays where computations are performed.
!          KPROF     - depth of work.
!          KSTABUF   - for a latitude IGL, KSTABUF(IGL) is the
!                      address of the element corresponding to
!                      (ILON=1,IGL) in the NPROMA arrays.
!          LDSETTLS  - .T./.F.: Stable/Conventional algorithm of trajectory
!                      research in the 2TLSL scheme.
!          PB15      - SLBUF1-buffer for interpolations (trajectory).
!          PB2       - SLBUF2-buf to communicate info from non lag. to lag. dyn.
!          PLSDEPI   - (Number of points by latitude) / (2 * PI) .
!          PCOLON    - cosine of the grid-point longitude on the computational sphere.
!          PSILON    - sine of the grid-point longitude on the computational sphere.
!          PGEMU     - sine of the grid-point geographical latitude.
!          PGSQM2    - cosine of the grid-point geographical latitude.
!          PGECLO    - cosine of the grid-point geographical longitude.
!          PGESLO    - sine of the grid-point geographical longitude.
!          PNORDL    - zonal component of the normalized vector directed
!                      towards the geographical north pole.
!          PNORDM    - meridian component of the normalized vector directed
!                      towards the geographical north pole.

!        OUTPUT:
!          PSCO5     - information about geographic position of interpol. point.
!          PLEV5     - vertical coordinate of the interpolation point.
!          PCCO5     - information about comput. space position of interpol. point.
!          PUF5,PVF5 - U-comp and V-comp of "(a/rs)*wind" necessary to
!                      find the position of the origin point,
!                      in a local repere linked to computational sphere.
!          KL0       - index of the four western points
!                      of the 16 points interpolation grid.
!          KLH0      - second value of index of the four western points
!                      of the 16 points interpolation grid if needed.
!          KLEV      - lower level of the vertical interpolation
!                      grid needed for vertical interpolations.
!          PLSCAW5   - linear weights (distances) for interpolations.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINA.
!        Is called by LAPINEA5 (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!      C. Temperton (ECMWF)
!      Original : 99/10/09

!     Modifications.
!     --------------
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   14-Jan-2005 C. Temperton  transfer computations from start of LAIDEP
!                             to end of LARMES.
!   08-Feb-2005 D. Salmond    SLADJTR replaced by LARMES5
!   F.Vana  09-Jan-2007 update of arguments for LARCINA
!   F.Vana  28-Aug-2007 update of arguments for LARCINA
!   30-Jun-2008 J. Masek      Updated arguments of LARCINA.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!   K. Yessad (Nov 2009): keep LLO.OR.LELTRA=T only.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   F. Vana 21-Feb-2011: update of weights dimensions (hor. turbulence)
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM    , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,NDGSAH   ,&
 & NDGENH   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG   ,NRLEVX
USE YOMDYN    , ONLY : NITMP    ,LELTRA   ,VETAON   ,VETAOX
USE YOMGEM    , ONLY : VETAH    ,VETAF
USE YOMMP     , ONLY : NASLB1
USE YOMRIP    , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2    , ONLY : NFLDSLB15,NFLDSLB2
USE PTRSLB15  , ONLY : MSLB1UR05,MSLB1VR05,MSLB1WR05
USE PTRSLB2   , ONLY : MSLB2URL5,MSLB2VRL5,MSLB2WRL5
USE INTDYN_MOD, ONLY : YYTCCO   ,YYTSCO   ,YYTRSCAW ,YYTLSCAW

!-------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NDGSAH:NDGENH) 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(NDGSAH:NDGENH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO5(NPROMA,NFLEVG,YYTSCO%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(NPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(NPROMA,NFLEVG,YYTCCO%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(NPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(NPROMA,NFLEVG,NITMP-1) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3,NITMP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAW5(NPROMA,NFLEVG,YYTLSCAW%NDIM,NITMP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: IDEP(NPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: IROT, JITER, JLEV, JROF, IHVI

REAL(KIND=JPRB)    :: ZPU5,ZLEVO5,ZINT5,ZPW5,ZPV5,ZSPHSV5, &
 & ZDTS62,ZDTSA,ZDTS22,ZNOR25

LOGICAL :: LLFINDVSEP
LOGICAL :: LLINTV
LOGICAL :: LLO
LOGICAL :: LLSLHD, LLSLHDQUAD

REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF5(NPROMA,NFLEVG,NITMP-1)

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES/ELARMES => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_KAPPA(1),ZUN_KAPPAM(1),ZUN_KAPPAH(1)
! b) input/output
INTEGER(KIND=JPIM) :: IUN_VSEPC
INTEGER(KIND=JPIM) :: IUN_VSEPL
! c) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_WFSM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUN_RSCAW5(NPROMA,NFLEVG,YYTRSCAW%NDIM)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.2   Miscellaneous preliminary initialisations.

! in practical LLO.OR.LELTRA is now always T
LLO=LDSETTLS

IF(LLO.OR.LELTRA) THEN
  ZDTS22=RDTS22*4
  ZDTSA=RDTSA*2
  ZDTS62=RDTS62*4
ELSE
  CALL ABOR1(' LARMES5: LLO.OR.LELTRA=F no longer supported')
ENDIF

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,NITMP

  !*       2.1   DETERMINATION OF THE ORIGIN POINT "O".

  ! Computation of the norm of the real wind vector.
  ! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
  ! then computation of the coordinates of the origin point "O".

  ZVETAON=(1.0_JPRB-VETAON)*VETAH(0)+VETAON*VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*VETAH(NFLEVG)+VETAOX*VETAF(NFLEVG)

  IF (JITER == 1) THEN

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! * computations on horizontal plans.

        ! ky: probably missing here the following lines
        ! PUF5(JROF,JLEV,1)=PB2(JROF,MSLB2URL5+JLEV-1)
        ! PVF5(JROF,JLEV,1)=PB2(JROF,MSLB2VRL5+JLEV-1)

        ZNOR25=( PB2(JROF,MSLB2URL5+JLEV-1)*PB2(JROF,MSLB2URL5+JLEV-1)&
         & +PB2(JROF,MSLB2VRL5+JLEV-1)*PB2(JROF,MSLB2VRL5+JLEV-1) )  
        PSCO5(JROF,JLEV,YYTSCO%M_COPHI,1)=1.0_JPRB-ZDTS22*ZNOR25
        ZSPHSV5=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ZINT5=( PB2(JROF,MSLB2URL5+JLEV-1)*PNORDL(JROF)&
         & +PB2(JROF,MSLB2VRL5+JLEV-1)*PNORDM(JROF))*ZSPHSV5  
        PSCO5(JROF,JLEV,YYTSCO%M_SINLA,1)=&
         & PGEMU(JROF)*PSCO5(JROF,JLEV,YYTSCO%M_COPHI,1)-ZINT5*PGSQM2(JROF)  
        PSCO5(JROF,JLEV,YYTSCO%M_COSCO,1)=&
         & PGSQM2(JROF)*PSCO5(JROF,JLEV,YYTSCO%M_COPHI,1)+ZINT5*PGEMU(JROF)  
        PSCO5(JROF,JLEV,YYTSCO%M_SINCO,1)=-( PB2(JROF,MSLB2URL5+JLEV-1)*PNORDM(JROF)&
         & -PB2(JROF,MSLB2VRL5+JLEV-1)*PNORDL(JROF) )*ZSPHSV5  

        ! * computations on a vertical.

        ZLEVO5=VETAF(JLEV)-RTDT*PB2(JROF,MSLB2WRL5+JLEV-1)
        ZLEVO5=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
        IF(LLO.OR.LELTRA) THEN
          PLEV5(JROF,JLEV,1)=ZLEVO5
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! * ZPU,ZPV are the coordinates of VM in the local repere
        !   related to F.

        IF(LELTRA) THEN
          ZPU5=PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPV5=-PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPW5=ZWF5(JROF,JLEV,JITER-1)
        ELSEIF(LLO) THEN
          ZPU5=0.5_JPRB*(PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PB2(JROF,MSLB2URL5+JLEV-1)*PNORDM(JROF)&
           & -PB2(JROF,MSLB2VRL5+JLEV-1)*PNORDL(JROF))  
          ZPV5=0.5_JPRB*(-PCCO5(JROF,JLEV,YYTCCO%M_RQY,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PCCO5(JROF,JLEV,YYTCCO%M_RQX,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PB2(JROF,MSLB2URL5+JLEV-1)*PNORDL(JROF)&
           & +PB2(JROF,MSLB2VRL5+JLEV-1)*PNORDM(JROF))  
          ZPW5=0.5_JPRB*(ZWF5(JROF,JLEV,JITER-1)+PB2(JROF,MSLB2WRL5+JLEV-1))
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        PSCO5(JROF,JLEV,YYTSCO%M_COPHI,JITER) =1.0_JPRB-ZDTS22*ZNOR25
        ZSPHSV5            =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ZINT5             =ZPV5*ZSPHSV5
        PSCO5(JROF,JLEV,YYTSCO%M_SINLA,JITER) = &
         & PGEMU(JROF)*PSCO5(JROF,JLEV,YYTSCO%M_COPHI,JITER)-ZINT5*PGSQM2(JROF)  
        PSCO5(JROF,JLEV,YYTSCO%M_COSCO,JITER) = &
         & PGSQM2(JROF)*PSCO5(JROF,JLEV,YYTSCO%M_COPHI,JITER)+ZINT5*PGEMU(JROF)  
        PSCO5(JROF,JLEV,YYTSCO%M_SINCO,JITER) =-ZPU5*ZSPHSV5

        ! * computations on a vertical.

        ZLEVO5=VETAF(JLEV)-RTDT*ZPW5
        ZLEVO5=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
        IF(LLO.OR.LELTRA) THEN
          PLEV5(JROF,JLEV,JITER)=ZLEVO5
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  !*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT "O".

  IF(JITER /= NITMP) THEN

    IHVI=0
    IROT=1
    ITIP=1
    LLFINDVSEP=.FALSE.
    LLINTV=.TRUE.

    CALL LARCINA(&
     & KST,KPROF,IHVI,KSTABUF,LLFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
     & ITIP,IROT,.FALSE.,PLSDEPI,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PSCO5(1,1,1,JITER),PLEV5(1,1,JITER),&
     & ZUN_KAPPA,ZUN_KAPPAM,ZUN_KAPPAH,PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
     & IUN_VSEPC,IUN_VSEPL,PCCO5(1,1,1,JITER),&
     & PUF5(1,1,JITER),PVF5(1,1,JITER),ZWF5(1,1,JITER),ZUN_WFSM,&
     & KL0(1,1,0,JITER),KLH0,KLEV,PLSCAW5(1,1,1,JITER),ZUN_RSCAW5,IDEP)

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES5',1,ZHOOK_HANDLE)
END SUBROUTINE LARMES5
