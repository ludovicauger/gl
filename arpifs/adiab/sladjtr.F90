SUBROUTINE SLADJTR(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN &
          &,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
          &,KULOUT,KBUF,KSTABUF,KBUFP &
          &,KITER,LDPLANE,LDSETTLS &
          &,LDELTRA &
          &,PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5 &
          &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
          &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
          &,PDTSA,PDTS62,PDTS22,PDT &
          &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
          &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
          &,PNORDL,PNORDM &
          &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
          &,PR5,PS5,PUF5,PVF5,PWF5 &
          &,CDLOCK)


#include "tsmbkind.h"

USE YOMMP    , ONLY : NSLCORE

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
!          KBUF    - number of buffers.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KBUFP   - position of the latitudes in the buffer.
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
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KDLUN
INTEGER_M,INTENT(IN) ::  KDLUX
INTEGER_M,INTENT(IN) ::  KDGUN
INTEGER_M,INTENT(IN) ::  KDGUX
INTEGER_M,INTENT(IN) ::  KULOUT
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KBUFP(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KITER
LOGICAL,INTENT(IN) ::  LDPLANE
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDELTRA
REAL_B,INTENT(IN) ::  PURL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL05(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVRL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PWRL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVETAF(0:KFLEV+1)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
INTEGER_M,INTENT(IN) ::  KRLEVX
INTEGER_M,INTENT(IN) ::  KVAUTF(0:KRLEVX)
INTEGER_M,INTENT(IN) ::  KVAUTN(0:KRLEVX)
REAL_B,INTENT(IN) ::  PVCUICO(4,0:KFLEV-1)
REAL_B,INTENT(IN) ::  PVRLEVX
INTEGER_M,INTENT(IN) ::  KSTTYP
REAL_B,INTENT(IN) ::  PDSTRET
REAL_B,INTENT(IN) ::  PC2M1
REAL_B,INTENT(IN) ::  PC2P1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PI
REAL_B,INTENT(IN) ::  PDEPI
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PDTSA
REAL_B,INTENT(IN) ::  PDTS62
REAL_B,INTENT(IN) ::  PDTS22
REAL_B,INTENT(IN) ::  PDT
REAL_B,INTENT(IN) ::  PLOCEN
REAL_B,INTENT(IN) ::  PMUCEN
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PCOLON(KPROMA)
REAL_B,INTENT(IN) ::  PSILON(KPROMA)
REAL_B,INTENT(IN) ::  PGEMU (KPROMA)
REAL_B,INTENT(IN) ::  PGSQM2(KPROMA)
REAL_B,INTENT(IN) ::  PGECLO(KPROMA)
REAL_B,INTENT(IN) ::  PGESLO(KPROMA)
REAL_B,INTENT(IN) ::  PNORDL(KPROMA)
REAL_B,INTENT(IN) ::  PNORDM(KPROMA)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PCOSCO5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(OUT) ::  PSINCO5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(OUT) ::  PSINLA5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(OUT) ::  PCOPHI5(KPROMA,KFLEV,KITER)
REAL_B,INTENT(OUT) ::  PLEV5  (KPROMA,KFLEV,KITER)
REAL_B,INTENT(OUT) ::  PR5 (KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(OUT) ::  PS5 (KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(OUT) ::  PUF5(KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(OUT) ::  PVF5(KPROMA,KFLEV,KITER-1)
REAL_B,INTENT(OUT) ::  PWF5(KPROMA,KFLEV,KITER-1)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

! * LOCAL REAL ARRAYS:
REAL_B :: ZLON5(KPROMA,KFLEV)
REAL_B :: ZLAT5(KPROMA,KFLEV)

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IWISA(4)
INTEGER_M :: IXLAG(6)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IROT, JITER, JLEV, JROF, IDUM

! * LOCAL REAL SCALARS:
REAL_B :: ZA0, ZAL0, ZALP9, ZAP9, ZAZ0, ZC0, ZCL0,&
          &ZDP, ZDP0, ZDTS22, ZDTS62, ZDTSA, &
          &ZI0, ZIL0, ZILP9, ZINT5, ZIP9, ZIZ0, &
          &ZL0, ZLEVB, ZLEVO5, ZLEVT, ZLL0, ZLLP9, ZLP9, &
          &ZLZ0, ZNOR25, ZO30, &
          &ZO3L0, ZO3LP9, ZO3P9, ZO3Z0, ZPU5, ZPV5, ZPW5, ZQ0, &
          &ZQL0, ZQLP9, ZQP9, ZQZ0, &
          &ZSPD0, ZSPDL0, ZSPHSV5, ZSV0, ZSVD0, ZSVDL0, &
          &ZSVL0, ZSVZ0, ZT0, ZTL0, ZTLP9, ZTP9, ZTZ0, &
          &ZU0, ZUL0, ZULP9, ZUP9, &
          &ZUZ0, ZV0, ZVL0, ZVLP9, &
          &ZVP9, ZVZ0, ZX, &
          &ZX0, ZY0, ZYL0, ZZAZ0, ZZIZ0, ZZLZ0, ZZO3Z0, &
          &ZZQZ0, ZZSVZ0, ZZTZ0, ZZUZ0, ZZVZ0

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LDUM, LLFULLIMP

! * LOCAL CHARACTER SCALARS:
CHARACTER*1 CLCONF

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'SLADJTR') CALL ABOR1('SLADJTR: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

CLCONF='A'
LLFULLIMP=.FALSE.

IWISA(3)=0
IWISA(4)=0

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
         &+PVRL5(JROF,JLEV)*PVRL5(JROF,JLEV) )
        PCOPHI5(JROF,JLEV,1)=_ONE_-ZDTS22*ZNOR25
        ZSPHSV5=ZDTSA*(_ONE_-ZDTS62*ZNOR25)
        ZINT5=( PURL5(JROF,JLEV)*PNORDL(JROF)&
         &+PVRL5(JROF,JLEV)*PNORDM(JROF))*ZSPHSV5
        PSINLA5(JROF,JLEV,1)=&
         &PGEMU(JROF)*PCOPHI5(JROF,JLEV,1)-ZINT5*PGSQM2(JROF)
        PCOSCO5(JROF,JLEV,1)=&
         &PGSQM2(JROF)*PCOPHI5(JROF,JLEV,1)+ZINT5*PGEMU(JROF)
        PSINCO5(JROF,JLEV,1)=-( PURL5(JROF,JLEV)*PNORDM(JROF)&
         &-PVRL5(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV5

!       * computations on a vertical.

        ZLEVO5=PVETAF(JLEV)-PDT*PWRL5(JROF,JLEV)
        ZLEVO5=MIN(ZLEVB,MAX(ZLEVT,ZLEVO5))
        IF((LDSETTLS.OR.LDELTRA).AND.(KITER > 1)) THEN
          PLEV5(JROF,JLEV,1)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,1)=_HALF_*(ZLEVO5+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * ZPU,ZPV are the coordinates of VM in the local repere
!         related to F.

        IF(LDSETTLS) THEN
          ZPU5= _HALF_*(PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           &+PURL5(JROF,JLEV)*PNORDM(JROF)&
           &-PVRL5(JROF,JLEV)*PNORDL(JROF))
          ZPV5=_HALF_*(-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)&
           &+PURL5(JROF,JLEV)*PNORDL(JROF)&
           &+PVRL5(JROF,JLEV)*PNORDM(JROF))
          ZPW5=_HALF_*(PWF5(JROF,JLEV,JITER-1)+PWRL5(JROF,JLEV))
        ELSE
          ZPU5=PR5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PS5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)
          ZPV5=-PS5(JROF,JLEV,JITER-1)*PUF5(JROF,JLEV,JITER-1)&
           &+PR5(JROF,JLEV,JITER-1)*PVF5(JROF,JLEV,JITER-1)
          ZPW5=PWF5(JROF,JLEV,JITER-1)
        ENDIF
        ZNOR25            =(ZPU5*ZPU5+ZPV5*ZPV5)
        IF(JITER == KITER) THEN
          PCOPHI5(JROF,JLEV,JITER) =_ONE_-PDTS22*ZNOR25
          ZSPHSV5           =PDTSA*(_ONE_-PDTS62*ZNOR25)
        ELSE
          PCOPHI5(JROF,JLEV,JITER) =_ONE_-ZDTS22*ZNOR25
          ZSPHSV5            =ZDTSA*(_ONE_-ZDTS62*ZNOR25)
        ENDIF
        ZINT5             =ZPV5*ZSPHSV5
        PSINLA5(JROF,JLEV,JITER) = &
         &PGEMU(JROF)*PCOPHI5(JROF,JLEV,JITER)-ZINT5*PGSQM2(JROF)
        PCOSCO5(JROF,JLEV,JITER) = &
         &PGSQM2(JROF)*PCOPHI5(JROF,JLEV,JITER)+ZINT5*PGEMU(JROF)
        PSINCO5(JROF,JLEV,JITER) =-ZPU5*ZSPHSV5

!       * computations on a vertical.

        ZLEVO5=PVETAF(JLEV)-PDT*ZPW5
        ZLEVO5=MIN(ZLEVB,MAX(ZLEVT,ZLEVO5))
        IF((LDSETTLS.OR.LDELTRA).AND.(JITER /= KITER)) THEN
          PLEV5(JROF,JLEV,JITER)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,JITER)=_HALF_*(ZLEVO5+PVETAF(JLEV))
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

    IWISA(1)=1
    IWISA(2)=3
    IROT=1
    IDUM=0
    LDUM=.FALSE.

!          Warning: ZX,ZX0,ZUL0,ZVL0,ZTL0,ZQL0,
!                   ZO3L0,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0,
!                   ZSVDL0,ZSPDL0,ZYL0,
!                   ZUZ0,ZVZ0,ZTZ0,ZQZ0,
!                   ZO3Z0,ZLZ0,ZIZ0,ZAZ0,ZSVZ0,
!                   ZDP,ZDP0,
!                   ZU0,ZV0,ZT0,ZQ0,
!                   ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,ZSVD0,ZSPD0,ZY0,
!                   ZZUZ0,ZZVZ0,ZZTZ0,ZZQZ0,
!                   ZZO3Z0,ZZLZ0,ZZIZ0,ZZAZ0,ZZSVZ0
!                   ZULP9,ZVLP9,ZTLP9,ZQLP9,ZLLP9,ZILP9,ZALP9,ZO3LP9
!                   ZUP9,ZVP9,ZTP9,ZQP9,ZLP9,ZIP9,ZAP9,ZO3P9
!                   are not used in this call of LARCIN.

    CALL LARCIN(CLCONF,LLFULLIMP &
     &,KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN &
     &,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX &
     &,IDUM,LDUM,LDUM,IDUM,KBUF,KSTABUF,KBUFP &
     &,IDUM,IDUM,LDUM,IWISA,IXLAG,IROT,LDPLANE,LDUM &
     &,LDUM,LDUM,LDUM,LDUM,LDUM,LDUM &
     &,LDUM,LDUM,LDUM,LDUM,LDUM,LDUM,LDUM &
     &,LDUM,LDUM,LDUM,LDUM,LDUM,LDUM,LDUM &
     &,KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2 &
     &,PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2 &
     &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
     &,PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER) &
     &,PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER) &
     &,PLEV5(1,1,JITER) &
! === begin of obsolete SLNI3TL scheme ========================================
     &,IDUM &
! ===  end  of obsolete SLNI3TL scheme ========================================
     &,PVETAF,PVETAH,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX &
     &,PURL05,PVRL05,PWRL05,ZX,ZX0 &
     &,ZUL0,ZVL0,ZUL0,ZVL0,ZTL0,ZTL0,ZQL0 &
     &,ZO3L0,ZLL0,ZIL0,ZAL0,ZSVL0,ZCL0 &
     &,ZSVDL0,ZSVDL0,ZSPDL0,ZSPDL0,ZYL0 &
! === begin of obsolete SLNI3TL scheme ========================================
     &,ZUZ0,ZVZ0,ZTZ0,ZQZ0 &
     &,ZO3Z0,ZLZ0,ZIZ0,ZAZ0,ZSVZ0 &
! ===  end  of obsolete SLNI3TL scheme ========================================
     &,ZULP9,ZVLP9,ZTLP9,ZQLP9,ZO3LP9,ZLLP9,ZILP9,ZALP9 &
     &,ZLON5,ZLAT5 &
     &,PR5(1,1,JITER),PS5(1,1,JITER) &
     &,PUF5(1,1,JITER),PVF5(1,1,JITER),PWF5(1,1,JITER),ZDP,ZDP0 &
     &,ZU0,ZV0,ZT0,ZQ0 &
     &,ZO30,ZL0,ZI0,ZA0,ZSV0,ZC0,ZSVD0,ZSPD0,ZY0 &
     &,ZZUZ0,ZZVZ0 &
! === begin of obsolete SLNI3TL scheme ========================================
     &,ZZTZ0,ZZQZ0 &
     &,ZZO3Z0,ZZLZ0,ZZIZ0,ZZAZ0,ZZSVZ0 &
! ===  end  of obsolete SLNI3TL scheme ========================================
     &,ZUP9,ZVP9,ZTP9,ZQP9,ZO3P9,ZLP9,ZIP9,ZAP9 &
     &,'LARCIN')

  ENDIF

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SLADJTR
