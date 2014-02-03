SUBROUTINE ESC2R(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,KTIMLEV, &
 & KSTAR2,KSTEP,KNETLS1,KEFRCL,LD1T,LDBIAS,LDESWLS,LDQCPL,LDTENC,LDALLTC,&
 & PTSTEP,PEWB1,PEWB2, &
 & PGMVCPL,PGMVSCPL,PGFLCPL,PGT3GMV,PGT3GMVS,PGT3GFL)

!**** *ESC2R* - Read in Large scale gridpoint/spectal data

!     Purpose :
!     -------
!      Read in large scale gridpoint data at instants where coupling files are read.
!      Interpolate in time, and put temporally interpolated couplers in PGT3GMV,
!      PGT3GMVS and PGT3GFL.

!**   Interface :
!     ----------
!       *CALL* *ESC2R(....)

!     Explicit arguments :
!     -------------------

!      INPUT:
!        KLON         : horizontal dimension of grid-point arrays.
!        KFLEV        : number of levels.
!        KDIMCPL_GMV  : number of coupled GMV fields.
!        KDIMCPL_GMVS : number of coupled GMVS fields.
!        KDIMCPL_GFL  : number of coupled GFL fields.
!        KTIMLEV      : 0, 1 o 9 if called from time t0, t1 ot t9 esp. 
!        KSTAR2       : first timestep of model.
!        KSTEP        : timestep numbering.
!        KNETLS1      : time step number of the first set of lateral boundary fields.
!        KEFRCL       : frequency of updating the lateral boundary coupling fields.
!                       The LBC fields will be updated every KEFRCL time steps.
!        LD1T         : T if one instant; F if temporal interpolation between at least two instants.
!        LDBIAS       : T if used in incremental DFI.
!        LDESWLS      : controls the ordering of sets of LBC in PGMVCPL, PGMVSCPL and PGFLCPL.
!                       For example, if there are two sets of LBC:
!                       LDESWLS=T: start by second set, then first set.
!                       LDESWLS=F: start by first set, then second set.
!        LDQCPL       : if T (resp. F), quadratic (resp. linear) temporal interpolation.
!        LDTENC       : T if tendency coupling of surface pressure is switched on.
!        LDALLTC      : relevant when LDTENC=T and linear temporal interpolation.
!                       T: tendency coupling of surf. pres. at every step.
!                       F: tend. coupl., except at every KEFRCL time steps.
!        PTSTEP       : timestep.
!        PEWB1,PEWB2  : temporal weights.
!                       For example, if temporal linear interpolation between two sets of LBC:
!                       PEWB1 = weight at instant of the first set of LBC
!                       PEWB2 = weight at instant of the second set of LBC

!      OPTIONAL INPUT:
!        PGMVCPL      : input GMV coupler at instants where couplers are read on files.
!        PGMVSCPL     : input GMVS coupler at instants where couplers are read on files.
!        PGFLCPL      : input GFL coupler at instants where couplers are read on files.

!      OPTIONAL OUTPUT:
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
!     Documentation of ARPEGE/ALADIN

!     Author
!     ------
!      V. Ducocq  *CNRM/GMAP*  METEO-FRANCE
!      Original : 92-04-16

!     Modifications.
!     -------------
!      Modified : 02-09-11 : C. Moussy(JMA): KTIMLEV=9 fo tendency coupling
!      Modified : 03-04-03 : P.Temonia: implement Radnoti's new coupling design
!      Modified : 03-10-01 : C.Moussy fill GT3GMV, GT3GMVS, GT3GFL instead of
!                            PDATA by GMVCPL,GMVSCPL,GFLCPL instead of GT3BUF
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O.Spaniel     Oct-2004 cleaning AL29
!      Y.Seity       Sept-2006 OMP optimisations from NEC
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSPBD   , ONLY : LSPBDC, SPA3CPL, SPA3BD, SPA2CPL, SPA2BD, &
  &LPREPSPBDC, SPA1CPL, SPA1BD
USE YOMDIM    , ONLY : NFLEVL, NSPEC2

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GFL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KTIMLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTAR2
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTEP
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KNETLS1
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
LOGICAL                 ,INTENT(IN)    :: LD1T
LOGICAL                 ,INTENT(IN)    :: LDBIAS
LOGICAL                 ,INTENT(IN)    :: LDESWLS
LOGICAL                 ,INTENT(IN)    :: LDQCPL
LOGICAL                 ,INTENT(IN)    :: LDTENC
LOGICAL                 ,INTENT(IN)    :: LDALLTC
REAL(KIND=JPRB)         ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB1
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB2
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGMVCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGMVSCPL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGFLCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GMV(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GMVS(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GFL(:,:,:)

!----------------------------------------------------------------------

!     ISWP0 : stat adess of 1st coupling data in  PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWP1 : stat adess of 1st o 2nd PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWP2 : stat adess of last coupling data in PGMVCPL,PGMVSCPL,PGFLCPL
INTEGER(KIND=JPIM) ::  ISWAP1, ISWAP2, ISWAP3, ISWP0, ISWP1, ISWP2

LOGICAL :: LLDOGMV,LLDOGMVS,LLDOGFL
REAL(KIND=JPRB) :: ZINC, ZWB0, ZWB1, ZWB2, ZWB3
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2R',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

!     1.1 Preliminary calculations
!         --------------------------

IF (.NOT.(KTIMLEV == 9 .OR. KTIMLEV == 0 .OR.KTIMLEV == 1)) THEN
  CALL ABOR1('ESC2R : KTIMLEV must be 9, 0 or 1')
ENDIF
IF (KTIMLEV == 9.AND.(.NOT.LDTENC)) THEN
  CALL ABOR1('ESC2R : ABOR1 CALLED: KTIMLEV == 9.AND.(.NOT.LDTENC)')
ENDIF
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
    ISWAP3=3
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
    ELSEIF(KTIMLEV == 9) THEN
      IF (KSTEP == KNETLS1) THEN
        CALL ABOR1('ESC2R : ABOR1 CALLED: KSTEP == KNETLS1 and KTIMLEV == 9')
      ELSEIF (PTSTEP > 0.0_JPRB) THEN
        ZWB2=PEWB2-1.0_JPRB
      ELSE
        ZWB2=PEWB2+1.0_JPRB
      ENDIF
    ENDIF
    ZWB1=ZWB2**2
    ZWB0=1.0_JPRB
  ELSE
    IF (KTIMLEV == 0) THEN
      ZWB1=PEWB1
      ZWB2=PEWB2
      ZWB3=0.0_JPRB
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
      ZWB3=0.0_JPRB
    ELSEIF(KTIMLEV == 9) THEN
      IF (KSTEP == KSTAR2.OR.(KSTEP == KNETLS1.AND..NOT.LDALLTC)) THEN
        CALL ABOR1('ESC2R : ABOR1 CALLED: should not be called with KTIMLEV == 9')
      ELSEIF(PTSTEP > 0.0_JPRB) THEN
        IF (KSTEP == KNETLS1) THEN
          ZWB3=1.0_JPRB/REAL(KEFRCL,JPRB)
          ZWB1=1.0_JPRB-ZWB3
          ZWB2=0.0_JPRB
        ELSE
          ZINC=-1.0_JPRB/REAL(KEFRCL,JPRB)
          IF (LDBIAS) THEN
            ZINC=-ZINC
          ENDIF
          ZWB1=PEWB1-ZINC
          ZWB2=PEWB2+ZINC
          ZWB3=0.0_JPRB
        ENDIF
      ELSE
        ZINC=1.0_JPRB/REAL(KEFRCL,JPRB)
        IF (LDBIAS) THEN
          ZINC=-ZINC
        ENDIF
        ZWB1=PEWB1-ZINC
        ZWB2=PEWB2+ZINC
        ZWB3=0.0_JPRB
      ENDIF
    ENDIF
  ENDIF
ENDIF
IF(LPREPSPBDC) THEN
  ZWB1=1._JPRB
  ZWB2=0._JPRB
ENDIF

!----------------------------------------------------------------------

!     2.     COMPUTE LARGE SCALE DATA FOR GMV
!            --------------------------------

IF(LSPBDC) THEN
!$OMP parallel
!$OMP workshare
  SPA3BD(1:NFLEVL,1:NSPEC2,:)=&
   & ZWB1*SPA3CPL(1:NFLEVL,1:NSPEC2,:,ISWAP1)+&
   & ZWB2*SPA3CPL(1:NFLEVL,1:NSPEC2,:,ISWAP2)
  SPA1BD(1:NFLEVL,1:2)=&
   & ZWB1*SPA1CPL(1:NFLEVL,1:2,ISWAP1)+&
   & ZWB2*SPA1CPL(1:NFLEVL,1:2,ISWAP2)
!$OMP end workshare nowait
!$OMP end parallel
ELSE
  IF (LLDOGMV) THEN
    IF (LD1T) THEN
!$OMP parallel
!$OMP workshare
      PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP2)
!$OMP end workshare nowait
!$OMP end parallel
    ELSE
      IF (LDQCPL) THEN
!$OMP parallel
!$OMP workshare
        PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
         & ZWB0*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP0)+ &
         & ZWB1*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1)+ &
         & ZWB2*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP2)
!$OMP end workshare nowait
!$OMP end parallel
      ELSE
        IF (LDTENC.AND.LDALLTC) THEN
!$OMP parallel
!$OMP workshare
          PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
           & ZWB1*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP1)+ &
           & ZWB2*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP2)+ &
           & ZWB3*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP3)
!$OMP end workshare nowait
!$OMP end parallel
        ELSE
!$OMP parallel
!$OMP workshare
          PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
           & ZWB1*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP1)+ &
           & ZWB2*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP2)
!$OMP end workshare nowait
!$OMP end parallel
        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     3.     COMPUTE LARGE SCALE DATA FOR GMVS
!            ---------------------------------

IF(LSPBDC) THEN
!$OMP parallel
!$OMP workshare
  SPA2BD(1:NSPEC2,:)=&
   & ZWB1*SPA2CPL(1:NSPEC2,:,ISWAP1)+&
   & ZWB2*SPA2CPL(1:NSPEC2,:,ISWAP2)
!$OMP end workshare nowait
!$OMP end parallel
ELSE 
  IF (LLDOGMVS) THEN
    IF (LD1T) THEN
!$OMP parallel
!$OMP workshare
      PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP2)
!$OMP end workshare nowait
!$OMP end parallel
    ELSE 
      IF (LDQCPL) THEN
!$OMP parallel
!$OMP workshare
        PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
         & ZWB0*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP0)+ &
         & ZWB1*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1)+ &
         & ZWB2*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP2)
!$OMP end workshare nowait
!$OMP end parallel
      ELSE
        IF (LDTENC.AND.LDALLTC) THEN
!$OMP parallel
!$OMP workshare
          PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
           & ZWB1*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP1)+ &
           & ZWB2*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP2)+ &
           & ZWB3*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP3)
!$OMP end workshare nowait
!$OMP end parallel
        ELSE
!$OMP parallel
!$OMP workshare
            PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
             & ZWB1*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP1)+ &
             & ZWB2*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP2)
!$OMP end workshare nowait
!$OMP end parallel
        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF
!----------------------------------------------------------------------

!     4.     COMPUTE LARGE SCALE DATA FOR GFL
!            --------------------------------

IF (LLDOGFL) THEN
  IF (LD1T) THEN
!$OMP parallel
!$OMP workshare
    PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP2)
!$OMP end workshare
!$OMP end parallel
  ELSE
    IF (LDQCPL) THEN
!$OMP parallel
!$OMP workshare
      PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
       & ZWB0*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP0)+ &
       & ZWB1*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1)+ &
       & ZWB2*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP2)
!$OMP end workshare
!$OMP end parallel
    ELSE
      IF (LDTENC.AND.LDALLTC) THEN
!$OMP parallel
!$OMP workshare
        PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
         & ZWB1*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP1)+ &
         & ZWB2*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP2)+ &
         & ZWB3*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP3)
!$OMP end workshare
!$OMP end parallel
      ELSE
!$OMP parallel
!$OMP workshare
        PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
         & ZWB1*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP1)+ &
         & ZWB2*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP2)
!$OMP end workshare
!$OMP end parallel
      ENDIF
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2R',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2R
