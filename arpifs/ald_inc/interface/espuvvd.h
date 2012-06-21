SUBROUTINE ESPUVVD(CDCONF,KFLSUR,KFLEV,PVOR,PDIV,PU,PV)

!**** *ESPUVVD - Calculation of VOR and DIV from U and V in spectral space

!     Purpose.
!     --------
!        Compute vorticity and divergence from u and v , and store the mean
!        of the wind components in SPA1

!**   Interface.
!     ----------
!        *CALL* *ESPUVVD(PSPVOR,PSPDIV,PU,PV,PUM,PVM)

!        Explicit arguments :
!        --------------------
!                      KFLSUR: FIRST DIMENSION OF THE SPECTRAL ARRAY
!                      KFLEV : NUMBER OF LEVELS
!                      PSPVOR: VORTICITY(OUTPUT)
!                      PSPDIV: DIVERGENCE(OUTPUT)
!                      PU    : U WIND COMPONENT(INPUT)
!                      PV    : V WIND COMPONENT(INPUT)


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         EZERO  - to take zero the whole local array
!         ESPWKB - interface between PU(PV) AND ZFFT
!         EUVVD  - calculation of VOR and DIV from U and V
!         EWKSPB - interface between ZFFT and PVOR(PSPDIV)


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-05-15

!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDIM   , ONLY : NSPEC2   ,NLED2    ,NLED5    ,NUMP
USE YEMDIM   , ONLY : NDGLSUR
USE YOMLAP   , ONLY : MYMS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KFLEV
INTEGER(KIND=JPIM) :: KFLSUR



REAL(KIND=JPRB) :: PVOR(KFLSUR,NSPEC2)
REAL(KIND=JPRB) :: PDIV(KFLSUR,NSPEC2)
REAL(KIND=JPRB) :: PU  (KFLSUR,NSPEC2)
REAL(KIND=JPRB) :: PV  (KFLSUR,NSPEC2)
REAL(KIND=JPRB) :: PUM(KFLEV)
REAL(KIND=JPRB) :: PVM(KFLEV)

CHARACTER*1 CDCONF

END SUBROUTINE ESPUVVD
