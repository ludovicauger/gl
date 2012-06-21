SUBROUTINE SLADJTR(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,&
 & KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KULOUT,KSTABUF,&
 & KITER,LDPLANE,LDSETTLS,&
 & LDELTRA,&
 & PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
 & PDTSA,PDTS62,PDTS22,PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PNORDL,PNORDM,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PR5,PS5,PUF5,PVF5,PWF5,&
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

#ifdef DOC
!**** *SLADJTR - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!     (Repeat of computations in LARMES, but useful results are saved
!     at each iteration - used by adjoint of semi-Lagrangian scheme)

!     Remark: AD code matches with an old version of the direct + TL
!     code where "LAPINE" had not yen been splitted into LAPINEA+LAPINEB.
!     Rewriting (using LAPINEAAD+LAPINEBAD) and cleaning (especially
!     comments and declaration of dummy arguments) has to be done
!     in the future.

!**   Interface.
!     ----------
!        *CALL* *SLADJTR(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KULOUT  - output logical unit.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KITER   - Number of iterations for computing the medium point.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot"-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind.
!          PVRL5   - V-component of the wind.
!          PWRL5   - "etadot"-component of the wind.
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
!          PDTSA   - (0.5 PDT /a)
!          PDTS62  - (0.5 PDT /a)*(0.5 PDT /a)/6 
!          PDTS22  - (0.5 PDT /a)*(0.5 PDT /a)/2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stratching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.
!        OUTPUT:
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
!          PR5     - first element of the wind displacement matrix.
!          PS5     - second element of the wind displacement matrix.
!          PUF5    - zonal velocity at medium point
!          PVF5    - meridional velocity at medium point
!          PWF5    - vertical velocity at medium point

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCIN.
!        Is called by LAPINEAD (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/10/09
!        Modifications:
!        C. Temperton 00-02-11: changed call to LARCIN 
!        C. Temperton 00-06-16: changed call to LARCIN again.... 
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KITER 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM)               :: KULOUT ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTSA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS62 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS22 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(KPROMA,KFLEV,KITER) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,KFLEV,KITER-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWF5(KPROMA,KFLEV,KITER-1) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * INPUT-TEST:
REAL(KIND=JPRB) :: ZLON5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZLAT5(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)

INTEGER(KIND=JPIM) :: IROT, JITER, JLEV, JROF, IDUM

REAL(KIND=JPRB) ::   ZC0(1), ZCL0(1),&
 & ZDP(1), ZDP0(1), ZDTS22, ZDTS62, ZDTSA, ZINT5, ZLEVB, ZLEVO5, ZLEVT, &
 & ZNOR25,  &
 & ZPU5, ZPV5, ZPW5,  &
 & ZSPD0(1), ZSPDL0(1), ZSPHSV5, ZSVD0(1), ZSVDL0(1), ZT0(1), ZTL0(1), &
 & ZU0(1), ZUL0(1), &
 & ZV0(1), ZVL0(1), ZX(1), &
 & ZX0(1), ZY0(1), ZYL0(1), &
 & ZZUZ0(1), ZZVZ0(1)  

LOGICAL :: LL_LDUM

CHARACTER (LEN = 1) ::  CLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "larcin.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('SLADJTR',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'SLADJTR') CALL ABOR1('SLADJTR: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

CLCONF='A'

IXLAG(:)=0

IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
  ZDTS22=PDTS22*4
  ZDTSA=PDTSA*2
  ZDTS62=PDTS62*4
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

! Computation of the norm of the real wind vector.
! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
! then computation of the coordinates of the medium point "M".
! If (LDSETTLS=T or LDELTRA=T)
! and JITER < KITER the origin point "O" is computed
! instead of the medium point "M", and "M" is computed only at
! the last iteration (JITER = KITER).

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * computations on horizontal plans.

        ZNOR25=( PURL5(JROF,JLEV)*PURL5(JROF,JLEV)&
         & +PVRL5(JROF,JLEV)*PVRL5(JROF,JLEV) )  
        PCOPHI5(JROF,JLEV,1)=1.0_JPRB-ZDTS22*ZNOR25
        ZSPHSV5=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ZINT5=( PURL5(JROF,JLEV)*PNORDL(JROF)&
         & +PVRL5(JROF,JLEV)*PNORDM(JROF))*ZSPHSV5  
        PSINLA5(JROF,JLEV,1)=&
         & PGEMU(JROF)*PCOPHI5(JROF,JLEV,1)-ZINT5*PGSQM2(JROF)  
        PCOSCO5(JROF,JLEV,1)=&
         & PGSQM2(JROF)*PCOPHI5(JROF,JLEV,1)+ZINT5*PGEMU(JROF)  
        PSINCO5(JROF,JLEV,1)=-( PURL5(JROF,JLEV)*PNORDM(JROF)&
         & -PVRL5(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV5  

!       * computations on a vertical.

        ZLEVO5=PVETAF(JLEV)-PDT*PWRL5(JROF,JLEV)
        ZLEVO5=MIN(ZLEVB,MAX(ZLEVT,ZLEVO5))
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          PLEV5(JROF,JLEV,1)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,1)=0.5_JPRB*(ZLEVO5+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * ZPU,ZPV are the coordinates of VM in the local repere
!         related to F.

        IF(LDSETTLS) THEN
          ZPU5= 0.5_JPRB*(PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PURL5(JROF,JLEV)*PNORDM(JROF)&
           & -PVRL5(JROF,JLEV)*PNORDL(JROF))  
          ZPV5=0.5_JPRB*(-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           & +PURL5(JROF,JLEV)*PNORDL(JROF)&
           & +PVRL5(JROF,JLEV)*PNORDM(JROF))  
          ZPW5=0.5_JPRB*(PWF5(JROF,JLEV,JITER-1)+PWRL5(JROF,JLEV))
        ELSE
          ZPU5=PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPV5=-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           & +PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)  
          ZPW5=PWF5(JROF,JLEV,JITER-1)
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        IF(JITER == KITER) THEN
          PCOPHI5(JROF,JLEV,JITER) =1.0_JPRB-PDTS22*ZNOR25
          ZSPHSV5           =PDTSA*(1.0_JPRB-PDTS62*ZNOR25)
        ELSE
          PCOPHI5(JROF,JLEV,JITER) =1.0_JPRB-ZDTS22*ZNOR25
          ZSPHSV5            =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR25)
        ENDIF
        ZINT5             =ZPV5*ZSPHSV5
        PSINLA5(JROF,JLEV,JITER) = &
         & PGEMU(JROF)*PCOPHI5(JROF,JLEV,JITER)-ZINT5*PGSQM2(JROF)  
        PCOSCO5(JROF,JLEV,JITER) = &
         & PGSQM2(JROF)*PCOPHI5(JROF,JLEV,JITER)+ZINT5*PGEMU(JROF)  
        PSINCO5(JROF,JLEV,JITER) =-ZPU5*ZSPHSV5

!       * computations on a vertical.

        ZLEVO5=PVETAF(JLEV)-PDT*ZPW5
        ZLEVO5=MIN(ZLEVB,MAX(ZLEVT,ZLEVO5))
        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PLEV5(JROF,JLEV,JITER)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,JITER)=0.5_JPRB*(ZLEVO5+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ENDIF

!*       2.2   DETERMINATION OF THE WIND AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!   If (LDSETTLS=T or LDELTRA=T)
!   and JITER < KITER the wind is interpolated at
!   the origin point "O" instead of at the medium point "M".
!   In the other cases the wind is interpolated at "M".

    IWISA=1
    IROT=1
    IDUM=0
    LL_LDUM=.FALSE.

!          Warning: ZX,ZX0,ZUL0,ZVL0,ZTL0,ZQL0,
!                   ZO3L0,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,
!                   ZSVDL0,ZSPDL0,ZYL0,
!                   ZDP,ZDP0,
!                   ZU0,ZV0,ZT0,ZQ0,
!                   ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,ZSVD0,ZSPD0,ZY0,
!                   ZZUZ0,ZZVZ0,
!                   ZULP9,ZVLP9,ZTLP9,ZQLP9,ZLLP9,ZILP9,ZALP9,ZO3LP9
!                   ZUP9,ZVP9,ZTP9,ZQP9,ZLP9,ZIP9,ZAP9,ZO3P9
!                   are not used in this call of LARCIN.

    CALL LARCIN(CLCONF,&
     & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
     & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
     & IDUM,KSTABUF,&
     & IWISA,IXLAG,IROT,LDPLANE,LL_LDUM,&
     & LL_LDUM,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),&
     & PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER),&
     & PLEV5(1,1,JITER),&
     & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
     & PURL05,PVRL05,PWRL05,ZX,ZX0,&
     & ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZTL0,&
     & ZCL0,&
     & ZSVDL0,ZSVDL0,ZSPDL0,ZSPDL0,ZYL0,&
     & ZLON5,ZLAT5,&
     & PR5(1,1,JITER),PS5(1,1,JITER),&
     & PUF5(1,1,JITER),PVF5(1,1,JITER),PWF5(1,1,JITER),ZDP,ZDP0,&
     & ZU0,ZV0,ZT0,&
     & ZC0,ZSVD0,ZSPD0,ZY0,&
     & ZZUZ0,ZZVZ0,&
     & 'LARCIN')  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SLADJTR',1,ZHOOK_HANDLE)
END SUBROUTINE SLADJTR
