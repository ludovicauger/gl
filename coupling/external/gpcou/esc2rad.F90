SUBROUTINE ESC2RAD(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,KTIMLEV, &
 & KEFRCL,LD1T,LDBIAS,LDESWLS,LDQCPL,PTSTEP,PEWB1,PEWB2, &
 & PGMVCPL,PGMVSCPL,PGFLCPL,PGT3GMV,PGT3GMVS,PGT3GFL)

!**** *ESC2RAD* - Read in Large scale gridpoint/spectal data: adjoint code

!     Purpose :
!     -------
!      see ESC2R.

!**   Interface :
!     ----------
!       *CALL* *ESC2RAD(....)

!     Explicit arguments :
!     -------------------

!      INPUT:
!        KLON         : horizontal dimension of grid-point arrays.
!        KFLEV        : number of levels.
!        KDIMCPL_GMV  : number of coupled GMV fields.
!        KDIMCPL_GMVS : number of coupled GMVS fields.
!        KDIMCPL_GFL  : number of coupled GFL fields.
!        KTIMLEV      : 0 or 1 if called from time t0 or t1 resp.
!        KEFRCL       : frequency of updating the lateral boundary coupling fields.
!                       The LBC fields will be updated every KEFRCL time steps.
!        LD1T         : T if one instant; F if temporal interpolation between at least two instants.
!        LDBIAS       : T if used in incremental DFI.
!        LDESWLS      : controls the ordering of sets of LBC in PGMVCPL, PGMVSCPL and PGFLCPL.
!                       For example, if there are two sets of LBC:
!                       LDESWLS=T: start by second set, then first set.
!                       LDESWLS=F: start by first set, then second set.
!        LDQCPL       : if T (resp. F), quadratic (resp. linear) temporal interpolation.
!        PTSTEP       : timestep.
!        PEWB1,PEWB2  : temporal weights.
!                       For example, if temporal linear interpolation between two sets of LBC:
!                       PEWB1 = weight at instant of the first set of LBC
!                       PEWB2 = weight at instant of the second set of LBC

!      OPTIONAL (input in direct code):
!        PGMVCPL      : input GMV coupler at instants where couplers are read on files.
!        PGMVSCPL     : input GMVS coupler at instants where couplers are read on files.
!        PGFLCPL      : input GFL coupler at instants where couplers are read on files.

!      OPTIONAL (output in direct code):
!        PGT3GMV      : output GMV coupler
!        PGT3GMVS     : output GMVS coupler
!        PGT3GFL      : output GFL coupler

!     Implicit arguments :
!     -------------------

!     Method.
!     ------

!     Externals. None
!     ---------

!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998

!     Author
!     ------
!      C. Fischer  *CNRM/GMAP*  METEO-FRANCE
!      Original : 98-11-19 after the cleaned esc2r from cycle AL09

!     Modifications.
!     -------------
!      Cornel Soci 03-05-23 : pruning
!      G. Radnoti  03-10-07 : adaptation to GMV/GFL
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GFL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KTIMLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
LOGICAL                 ,INTENT(IN)    :: LD1T
LOGICAL                 ,INTENT(IN)    :: LDBIAS
LOGICAL                 ,INTENT(IN)    :: LDESWLS
LOGICAL                 ,INTENT(IN)    :: LDQCPL
REAL(KIND=JPRB)         ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB1
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB2
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGMVCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGMVSCPL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGFLCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGT3GMV(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGT3GMVS(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGT3GFL(:,:,:)

!----------------------------------------------------------------------

!     ISWP0 : stat adess of 1st coupling data in  PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWP1 : stat adess of 1st o 2nd PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWP2 : stat adess of last coupling data in PGMVCPL,PGMVSCPL,PGFLCPL
INTEGER(KIND=JPIM) ::  ISWAP1, ISWAP2, ISWP0, ISWP1, ISWP2

LOGICAL :: LLDOGMV,LLDOGMVS,LLDOGFL

REAL(KIND=JPRB) :: ZINC, ZWB0, ZWB1, ZWB2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2RAD',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

!     1.1 Preliminary calculations
!         --------------------------

LLDOGMV=PRESENT(PGMVCPL).AND.PRESENT(PGT3GMV)
LLDOGMVS=PRESENT(PGMVSCPL).AND.PRESENT(PGT3GMVS)
LLDOGFL=PRESENT(PGFLCPL).AND.PRESENT(PGT3GFL)

!     1.2 Adresses of the coupling datasets
!         ---------------------------------

IF (LD1T) THEN
  IF (LDESWLS) THEN
    ISWAP2=1
  ELSE
    ISWAP2=2
  ENDIF
ELSE
  IF (LDQCPL) THEN
    ISWP0=1
    ISWP1=2
    ISWP2=3
  ELSE
    IF (LDESWLS) THEN
      ISWAP1=2
      ISWAP2=1
    ELSE
      ISWAP1=1
      ISWAP2=2
    ENDIF
  ENDIF
ENDIF

!     1.3 Time management
!         ---------------

IF (.NOT.LD1T) THEN
  IF (LDQCPL) THEN
    IF (KTIMLEV == 0)THEN
      ZWB2=PEWB2
    ELSEIF(KTIMLEV == 1) THEN
      IF (PTSTEP > 0.0_JPRB) THEN
        ZWB2=PEWB2+1.0_JPRB
      ELSE
        ZWB2=PEWB2-1.0_JPRB
      ENDIF
    ELSE
      CALL ABOR1('ESC2RAD : INTERNAL ERROR KTIMLEV')
    ENDIF
    ZWB1=ZWB2**2
    ZWB0=1.0_JPRB
  ELSE
    IF (KTIMLEV == 0) THEN
      ZWB1=PEWB1
      ZWB2=PEWB2
    ELSEIF(KTIMLEV == 1) THEN
      IF (PTSTEP > 0.0_JPRB) THEN
        ZINC=1.0_JPRB/REAL(KEFRCL,JPRB)
      ELSE
        ZINC=-1.0_JPRB/REAL(KEFRCL,JPRB)
      ENDIF
      IF (LDBIAS) THEN
        !ms incremental DFI => extrapolation forward => ZINC vice versa
        ZINC=-1.0_JPRB*ZINC
      ENDIF
      ZWB1=PEWB1-ZINC
      ZWB2=PEWB2+ZINC
    ELSE
      CALL ABOR1('ESC2RAD : INTERNAL ERROR KTIMLEV')
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     2.     COMPUTE LARGE SCALE DATA FOR GMV
!            --------------------------------

IF (LLDOGMV) THEN
  IF (LD1T) THEN
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP2)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
  ELSE
    IF (LDQCPL) THEN
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP0)=ZWB0*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1)=ZWB1*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP2)=ZWB2*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    ELSE
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP1)=ZWB1*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
      PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP2)=ZWB2*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     3.     COMPUTE LARGE SCALE DATA FOR GMVS
!            ---------------------------------

IF (LLDOGMVS) THEN
  IF (LD1T) THEN
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP2)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
  ELSE
    IF (LDQCPL) THEN
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP0)=ZWB0*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1)=ZWB1*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP2)=ZWB2*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    ELSE
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP1)=ZWB1*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
      PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP2)=ZWB2*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     4.     COMPUTE LARGE SCALE DATA FOR GFL
!            --------------------------------

IF (LLDOGFL) THEN
  IF (LD1T) THEN
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP2)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  ELSE
    IF (LDQCPL) THEN
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP0)=ZWB0*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1)=ZWB1*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP2)=ZWB2*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
    ELSE
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP1)=ZWB1*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
      PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP2)=ZWB2*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2RAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2RAD
