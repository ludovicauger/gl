SUBROUTINE RNDECAY ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
 ! - INPUT  2D .
 & PGHG,&
 ! - UPDATE 2D .
 & PTENGHG)  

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

! - 2D (1:KLEV) .

!       PGHG      : MASS MIXING RATIO OF RADON

! -   UPDATED ARGUMENTS.
!     -----------------
! - 2D (1:KLEV) TENDENCY .
!       PTENGHG    :  PHOTOCHEMICAL TENDENCY FOR RADON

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY2  , ONLY : TSPHY
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGHG(KLON,KLEV,1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENGHG(KLON,KLEV,1) 
REAL(KIND=JPRB) :: ZANEX(KLON,KLEV)

INTEGER(KIND=JPIM) :: JLEV, JLON

REAL(KIND=JPRB) :: ZDECAY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*
!     ------------------------------------------------------------------

!         PRELIMINARY COMPUTATIONS AND VARIOUS INITIALIZATIONS

IF (LHOOK) CALL DR_HOOK('RNDECAY',0,ZHOOK_HANDLE)
ZDECAY=2.11E-06_JPRB


!*   COMPUTATION OF MIXING RATIO AT TIME T+DT

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZANEX(JLON,JLEV)=EXP(-TSPHY*ZDECAY)*PGHG(JLON,JLEV,1)  
  ENDDO
ENDDO

!*   COMPUTATION OF THE ACTUAL TREND

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZANEX(JLON,JLEV)=(ZANEX(JLON,JLEV)-PGHG(JLON,JLEV,1))/TSPHY
!    UPDATE RADON TENDENCY            
    PTENGHG(JLON,JLEV,1)=PTENGHG(JLON,JLEV,1)+ZANEX(JLON,JLEV)
!    PTENGHG(JLON,JLEV,1)=-MIN(-PTENGHG(JLON,JLEV,1)*TSPHY,PGHG(JLON,JLEV,1))/TSPHY
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('RNDECAY',1,ZHOOK_HANDLE)
END SUBROUTINE RNDECAY
