SUBROUTINE O3CHEM ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KVCLIS,PGEMU,PMU0,&
! - INPUT  2D .
                   &PAPRS,PAPRSF,PKOZO,PDELP,PT,PO3,PA,&
! - UPDATE 2D .
                   &PTENO3)

!**** *O3CHEM* PHOTOCHEMICAL FLUX AND TENDENCY

!     PURPOSE.
!     -------
!     - CALCULATION OF OZONE FLUX AND TENDENCY
!       DUE TO PHOTOCHEMICAL SOURCES AND SINKS
!       (MIXING RATIO RELATIVE TO MASS)

!**   Interface.
!     ----------
!        *CALL* *O3CHEM*

!-----------------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     -------------------

! - DIMENSIONS ETC.

!       KIDIA     : START OF HORIZONTAL LOOP
!       KFDIA     : END   OF HORIZONTAL LOOP
!       KLON      : HORIZONTAL DIMENSION
!       KTDIA     : START OF THE VERTICAL LOOP IN THE PHYSICS
!                   (IF SOME LEVELS ARE SKIPPED AT THE TOP OF THE MODEL).
!       KLEV      : END OF VERTICAL LOOP AND VERTICAL DIMENSION
!       KVCLIS    : NUMBER OF PHOTOCHEMICAL COEFFICIENTS
!       PGEMU     : SINE OF LATITUDE
!       PMU0      : LOCAL COSINE OF INSTANTANEOUS SOLAR ZENITH ANGLE



! - 2D (0:KLEV) .

!       PAPRS     : PRESSURE ON HALF-LEVELS.

! - 2D (1:KLEV) .

!       PAPRSF    : PRESSURE ON FULL LEVELS. 
!       PDELP     : LAYER THICKNESS IN PRESSURE UNITS.
!       PKOZO     : PHOTOCHEMICAL COEFFICIENTS COMPUTED FROM A
!                   2D PHOTOCHEMICAL MODEL (KVCLIS=8)
!       PT        : TEMPERATURE
!       PO3       : MASS MIXING RATIO OF OZONE
!       PA        : CLOUD FRACTION


! -   UPDATED ARGUMENTS.
!     -----------------
! - 2D (1:KLEV) TENDENCY .
!       PTENO3     :  PHOTOCHEMICAL TENDENCY FOR OZONE

!-----------------------------------------------------------------------

!     Externals.
!     ---------

!     Method.
!     -------

!      D(PO3) / DT = PKOZO2 + PKOZO3 * ( PO3  - PKOZO1 )
!                           + PKOZO5 * ( PT   - PKOZO4 )
!                           + PKOZO7 * ( ZCO3 - PKOZO6 )
!                           - PKOZO8 * PPEECL * PPEECL * PO3
!      where PPEECL is the Equivalent Chlorine content of the stratosphere
!      for the actual year. The chemistry in only on in daylight, and the
!      heterogeneous chemistry is only turned on below a threshold
!      temperature (ZTEMP = 195 K).
!      


!     Reference.
!    -----------
!         CARIOLLE ET DEQUE, JGR,91,10.825,1986

!     Author
!    --------
!         96-12-05, A. Untch (based on ACOZONE by A. Lasserre-Bigorry)

!     Modifications :
!    ----------------
!         99-10-21, E. Holm : Added heterogeneous chemistry parameterization
!                             and use photochemistry in sunlight only
!         2000-05-08, A. Dethof: Fix bug in heterogeneous chemistry 
!                                parameterization
!         2000-10-06, E. Holm: New heterogeneous chemistry formulation
!                              with coefficients and Cl-concentration
!                              from Pascal Simon, MF
!         2002-01-17, A. Dethof: Introduce check for negative ozone:
!                             ZANEX(JLON,JLEV)=MAX(1.E-9_JPRB,ZANEX(JLON,JLEV)).
!                             Use chemistry all the time, apart from
!                             heterogeneous chemistry which is still only
!                             used in sunlight.
!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG,RPI
USE YOMPHY2  , ONLY : TSPHY
USE YOMRIP   , ONLY : RDECLI
USE YOMOZOSM , ONLY : PPEECL
IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA
INTEGER_M :: KVCLIS

REAL_B :: PGEMU(KLON),PMU0(KLON)&
    &,PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV),PDELP(KLON,KLEV)&
    &,PKOZO(KLON,KLEV,KVCLIS)&
    &,PT(KLON,KLEV),PO3(KLON,KLEV),PA(KLON,KLEV)&
    &,PTENO3(KLON,KLEV)
REAL_B :: ZCO3(KLON,KLEV),ZANEX(KLON,KLEV),ZDELPS(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZEPS, ZRAPP,ZLIGHT(KLON), ZTEMP, ZTANLAT

!*
!     ------------------------------------------------------------------

!         PRELIMINARY COMPUTATIONS AND VARIOUS INITIALIZATIONS

ZEPS=1.E-11_JPRB

!         CHEMISTRY PARAMETERS
!         1. Use chemistry in daylight only and there scale relaxation 
!            rate by the fractional length of the day (limited < 2)
!         2. Turn heterogeneous destruction on below 195K,( in presence of
!            clouds) and at high latidudes, above 50N/S
!
DO JLON=KIDIA,KFDIA
  ZTANLAT=TAN(RDECLI)*PGEMU(JLON)/SQRT(ZEPS+_ONE_-PGEMU(JLON)**2)
  IF(ABS(ZTANLAT).GE._ONE_)THEN
    ZLIGHT(JLON)=_HALF_+SIGN(_HALF_,PMU0(JLON)-ZEPS)
  ELSE
    ZLIGHT(JLON)=(_HALF_+SIGN(_HALF_,PMU0(JLON)-ZEPS))&
   &             /MAX((_ONE_-ACOS(ZTANLAT)/RPI),_HALF_)
  ENDIF
ENDDO
ZTEMP=195._JPRB
!    COMPUTATION OF UPPER HALF-LAYER DEPTH FOR THE WHOLE ATMOSPHERIC COLUMN

!       ZDELPS   : UPPER HALF-LAYER DEPTH

DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    ZDELPS(JLON,JLEV)=PAPRSF(JLON,JLEV)-PAPRS (JLON,JLEV-1)
  ENDDO
ENDDO

!    INITIALIZATION TO ZERO

ZCO3(:,1)=_ZERO_

!*   COMPUTATION OF MIXING RATIO AT TIME T+DT

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZANEX(JLON,JLEV)=PO3(JLON,JLEV)&
   & +TSPHY&
   &  *( PKOZO(JLON,JLEV,2)&
   &    +PKOZO(JLON,JLEV,5)*(PT(JLON,JLEV)  -PKOZO(JLON,JLEV,4))&
   &    +PKOZO(JLON,JLEV,7)*(ZCO3(JLON,JLEV)-PKOZO(JLON,JLEV,6))&
   &    -PKOZO(JLON,JLEV,1)*                 PKOZO(JLON,JLEV,3) )
    ZRAPP=_ONE_&
   & -TSPHY&
   &  *( PKOZO(JLON,JLEV,3)&
   &    +PKOZO(JLON,JLEV,7)*ZDELPS(JLON,JLEV)/RG&
   &    - ZLIGHT(JLON)*(_HALF_+SIGN(_HALF_,ZTEMP-PT(JLON,JLEV)))&
   &     *PPEECL*PPEECL*PKOZO(JLON,JLEV,8) )
    ZANEX(JLON,JLEV)=ZANEX(JLON,JLEV)/ZRAPP
    ZANEX(JLON,JLEV)=MAX(1.E-9_JPRB,ZANEX(JLON,JLEV))
    IF(JLEV < KLEV)&
   &  ZCO3(JLON,JLEV+1)=ZCO3(JLON,JLEV)&
   &                    +PDELP(JLON,JLEV)*ZANEX(JLON,JLEV)/RG
  ENDDO
ENDDO

!*   COMPUTATION OF THE ACTUAL TREND

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZANEX(JLON,JLEV)=(ZANEX(JLON,JLEV)-PO3(JLON,JLEV))/TSPHY
!    UPDATE OZONE TENDENCY            
    PTENO3(JLON,JLEV)=PTENO3(JLON,JLEV)+ZANEX(JLON,JLEV)
  ENDDO
ENDDO

RETURN
END SUBROUTINE O3CHEM
