SUBROUTINE ESC2RAD(KTIMLEV,PGT3GMV,PGT3GMVS,PGT3GFL,KLON)

!**** *ESC2RAD* - Write in Large scale gridpoint/spectral array

!     Purpose : Write in Large scale gridpoint/spectral array
!     -------   Project linearly in time the sensitivity to the Large Scale
!                forcing that is stored in the "local to a task"
!                array  PDATA.

!               Funny enough, this "time"-projection of the instantaneous
!               gradient with respect to the lateral boundaries is not
!               recommended in the Gustafsson paper (without much details).
!               It is however proposed as a convenient bypass for the adjoint
!               LBC formulation.
!               This routine therefore provides new values for the LBC
!               gradients on the Intermediate and Extension zones at
!               every timestep, BUT these gradients are defined for the
!               two coupling times in the model. Thus, the routine provides
!               gradients for 24, 18, 12, 6, 0 if the adjoint is run over
!               a 24 hour trajectory with a 6 hourly coupling.

!** Interface :
!   ----------
!     *CALL* *ESC2RAD(....)
!   Explicit arguments :
!   -------------------
!           KTIMLEV: 0 or 1 if called from time t0 or t1 resp.
!           LDGP   : .TRUE. for gridpoint computation ; else spectral computation
!           KGL    : first y of packet            (input)
!           KFIELDS: number of horizontal fields in PDATA (input)
!           PDATA  : "local to a task" array (output)
!           KDIM   : horizontal dimension of PDATA

!              Implicit arguments :  A few ...
!              -------------------
!     Method.
!     ------
!     Externals. None
!     ---------
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer  *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 98-11-19
!                   after the cleaned esc2r from cycle AL09
!        Claude Fischer 99-08-02 : phase to cy11t2 on ryad's modif in esc2r
!        Cornel Soci 03-05-23 : pruning
!        G. Radnoti  03-10-07 : adaptation to GMV/GFL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY :    NFLEVG
USE YEMCT3   , ONLY : EWB1     ,EWB2     ,LESWLS
USE YOMCT0   , ONLY : NCONF
USE YEMGT3B  , ONLY : GMVCPL, GMVSCPL, GFLCPL 
USE YEMDYN   , ONLY : NEFRCL   ,NDIMCPL
USE YOMDYN   , ONLY : TSTEP
USE YOMINI   , ONLY : LBIAS
USE YEMCT0   , ONLY : LQCPL
USE YOMGMV   , ONLY:  YT0

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIMLEV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GMV(KLON,NFLEVG,YT0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GMVS(KLON,YT0%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GFL(KLON,NFLEVG,NDIMCPL) 

!----------------------------------------------------------------------

!     ISWP0 : start adress of 1st coupling data in GT3BUF/SP3UBC if quadratic coupling
!     ISWP1 : start adress of 1st or 2nd (if quadratic coupling) coupling data
!             in GT3BUF/SP3UBC
!     ISWP2 : start adress of last coupling data in GT3BUF/SP3UBC
INTEGER(KIND=JPIM) ::  ISWAP1, ISWAP2, ISWP0, ISWP1, ISWP2

REAL(KIND=JPRB) :: ZINC, ZWB0, ZWB1, ZWB2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2RAD',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

!     1.2 Adresses of the coupling datasets
!         ---------------------------------

IF (LQCPL) THEN
  ISWP0=1
  ISWP1=2
  ISWP2=3
ELSE
  IF (LESWLS) THEN
    ISWAP1=2
    ISWAP2=1
  ELSE
    ISWAP1=1
    ISWAP2=2
  ENDIF
ENDIF

!     1.3 Time management
!         ---------------

IF ( NCONF /= 701 ) THEN
  IF (LQCPL) THEN
    IF (KTIMLEV == 0)THEN
      ZWB2=EWB2
    ELSEIF(KTIMLEV == 1) THEN
      IF (TSTEP > 0.0_JPRB) THEN
        ZWB2=EWB2+1.0_JPRB
      ELSE
        ZWB2=EWB2-1.0_JPRB
      ENDIF
    ELSE
      CALL ABOR1('ESC2RAD : INTERNAL ERROR KTIMLEV')
    ENDIF
    ZWB1=ZWB2**2
    ZWB0=1.0_JPRB
  ELSE
    IF (KTIMLEV == 0) THEN
      ZWB1=EWB1
      ZWB2=EWB2
    ELSEIF(KTIMLEV == 1) THEN
      IF (TSTEP > 0.0_JPRB) THEN
        ZINC=1.0_JPRB/REAL(NEFRCL,JPRB)
      ELSE
        ZINC=-1.0_JPRB/REAL(NEFRCL,JPRB)
      ENDIF
      IF (LBIAS) THEN
!ms           incremental DFI => extrapolation forward => ZINC vice versa
        ZINC=-1.0_JPRB*ZINC
      ENDIF
      ZWB1=EWB1-ZINC
      ZWB2=EWB2+ZINC
    ELSE
      CALL ABOR1('ESC2RAD : INTERNAL ERROR KTIMLEV')
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     2.     COMPUTE LARGE SCALE DATA
!            ------------------------

!       2.1 Gridpoint data
!           --------------

!       2.1.2 Compute
!             -------

IF (NCONF == 701) THEN
  GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP2)=PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)
  GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP2)=PGT3GMVS(1:KLON,1:YT0%NDIMS)
  GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP2)=PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)
ELSE
  IF (LQCPL) THEN
    GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWP0)=ZWB0*PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)
    GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWP1)=ZWB1*PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)
    GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWP2)=ZWB2*PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)
    GMVSCPL(1:KLON,1:YT0%NDIMS,ISWP0)=ZWB0*PGT3GMVS(1:KLON,1:YT0%NDIMS)
    GMVSCPL(1:KLON,1:YT0%NDIMS,ISWP1)=ZWB1*PGT3GMVS(1:KLON,1:YT0%NDIMS)
    GMVSCPL(1:KLON,1:YT0%NDIMS,ISWP2)=ZWB2*PGT3GMVS(1:KLON,1:YT0%NDIMS)
    GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWP0)=ZWB0*PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)
    GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWP1)=ZWB1*PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)
    GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWP2)=ZWB2*PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)
  ELSE
    GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP1)=ZWB1*PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)
    GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP2)=ZWB2*PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)
    GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP1)=ZWB1*PGT3GMVS(1:KLON,1:YT0%NDIMS)
    GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP2)=ZWB2*PGT3GMVS(1:KLON,1:YT0%NDIMS)
    GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP1)=ZWB1*PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)
    GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP2)=ZWB2*PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)
  ENDIF
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2RAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2RAD
