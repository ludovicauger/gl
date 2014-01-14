SUBROUTINE ESC2RAD(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,KTIMLEV, &
 & KSTOP,KEFRCL,KSTEP,LDBIAS,LDQCPL,PTSTEP,PEWB,&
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
!        KSTOP        : number of timesteps of model.
!        KEFRCL       : frequency of updating the lateral boundary coupling fields.
!                       The LBC fields will be updated every KEFRCL time steps.
!        KSTEP        : Actual timestep
!        LDBIAS       : T if used in incremental DFI.
!        LDQCPL       : if T (resp. F), quadratic (resp. linear) temporal interpolation.
!        PTSTEP       : timestep.
!        PEWB         : Weights for time interpolation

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
!      B. Bochenek (Oct 2013): LDESWLS, PEWB1, PEWB2 removed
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
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTOP
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTEP
LOGICAL                 ,INTENT(IN)    :: LDBIAS
LOGICAL                 ,INTENT(IN)    :: LDQCPL
REAL(KIND=JPRB)         ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB(0:KSTOP,1:4,0:9)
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


!     2.     COMPUTE LARGE SCALE DATA FOR GMV
!            --------------------------------

IF (LLDOGMV) THEN
  IF (LDQCPL) THEN
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PEWB(KSTEP,1,1)*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PEWB(KSTEP,2,1)*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)=PEWB(KSTEP,3,1)*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
  ELSE
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)=PEWB(KSTEP,1,KTIMLEV)*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)=PEWB(KSTEP,2,KTIMLEV)*PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     3.     COMPUTE LARGE SCALE DATA FOR GMVS
!            ---------------------------------

IF (LLDOGMVS) THEN
  IF (LDQCPL) THEN
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PEWB(KSTEP,1,1)*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PEWB(KSTEP,2,1)*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)=PEWB(KSTEP,3,1)*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
  ELSE
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)=PEWB(KSTEP,1,KTIMLEV)*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)=PEWB(KSTEP,2,KTIMLEV)*PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     4.     COMPUTE LARGE SCALE DATA FOR GFL
!            --------------------------------

IF (LLDOGFL) THEN
  IF (LDQCPL) THEN
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PEWB(KSTEP,1,1)*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PEWB(KSTEP,2,1)*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)=PEWB(KSTEP,3,1)*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  ELSE
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)=PEWB(KSTEP,1,KTIMLEV)*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)=PEWB(KSTEP,2,KTIMLEV)*PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  ENDIF
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2RAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2RAD
