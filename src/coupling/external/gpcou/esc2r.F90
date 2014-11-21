SUBROUTINE ESC2R(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,KTIMLEV, &
 & KSTOP,KSTDFIFW,KSTDFIBW,KSTEP,KNETLS1,KEFRCL,LDBIAS,LDQCPL,LDCCPL,LDTENC,LDALLTC,&
 & PTSTEP,PEWB,PEWBDFIFW,PEWBDFIBW,LDDFISTEP,&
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
!        KSTOP        : number of timesteps of model.
!        KSTDFIFW     : number of forewards DFI timesteps.
!        KSTDFIBW     : number of backwards DFI timesteps.
!        KSTEP        : timestep numbering.
!        KNETLS1      : time step number of the first set of lateral boundary fields.
!        KEFRCL       : frequency of updating the lateral boundary coupling fields.
!                       The LBC fields will be updated every KEFRCL time steps.
!        LDBIAS       : T if used in incremental DFI.
!        LDQCPL       : if T (resp. F), quadratic (resp. linear) temporal interpolation.
!        LDCCPL       : if T (resp. F), cubic (resp. linear) temporal interpolation.
!        LDTENC       : T if tendency coupling of surface pressure is switched on.
!        LDALLTC      : relevant when LDTENC=T and linear temporal interpolation.
!                       T: tendency coupling of surf. pres. at every step.
!                       F: tend. coupl., except at every KEFRCL time steps.
!        PTSTEP       : timestep.
!        PEWB         : Weights for time interpolation
!        PEWDFIFW     : Weight for foreward dfi time-interpolation
!        PEWDFIBW     : Weight for backward dfi time-interpolation
!        LDDFISTEP    : T if dfi step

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
!      B. Bochenek (Oct 2013): LDESWLS, PPEWB*, ZWB*, ZINC, ISWAP* removed
!                              separate DFI computation
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSPBD   , ONLY : LSPBDC, SPA3CPL, SPA3BD, SPA2CPL, SPA2BD, &
  &LPREPSPBDC, SPA1CPL, SPA1BD
USE YOMDIM    , ONLY : NSPEC2
USE YOMDIMV   , ONLY : NFLEVL

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GFL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KTIMLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTOP
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTDFIFW
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTDFIBW
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSTEP
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KNETLS1
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
LOGICAL                 ,INTENT(IN)    :: LDBIAS
LOGICAL                 ,INTENT(IN)    :: LDQCPL
LOGICAL                 ,INTENT(IN)    :: LDCCPL
LOGICAL                 ,INTENT(IN)    :: LDTENC
LOGICAL                 ,INTENT(IN)    :: LDALLTC
REAL(KIND=JPRB)         ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWB(0:KSTOP,1:4,0:9)
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWBDFIFW(0:2*KSTDFIFW,1:2,0:9,0:1)
REAL(KIND=JPRB)         ,INTENT(IN)    :: PEWBDFIBW(0:2*KSTDFIBW,1:2,0:9,0:1)
LOGICAL        ,OPTIONAL,INTENT(IN)    :: LDDFISTEP
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGMVCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGMVSCPL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGFLCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GMV(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GMVS(:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GFL(:,:,:)


!----------------------------------------------------------------------


INTEGER(KIND=JPIM) :: ILBIAS
LOGICAL :: LLDOGMV,LLDOGMVS,LLDOGFL,LLDFISTEP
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
IF (PRESENT(LDDFISTEP)) THEN
  LLDFISTEP=LDDFISTEP
ELSE
  LLDFISTEP=.FALSE.
ENDIF

IF (LDBIAS) THEN
  ILBIAS=1
ELSE
  ILBIAS=0
ENDIF

!----------------------------------------------------------------------

!     2.     DFI COMPUTATION
!            --------------------------------


IF (LLDFISTEP) THEN
  IF (PTSTEP>0.0_JPRB) THEN

    IF (LLDOGMV) THEN
      PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
        & PEWBDFIFW(KSTEP,1,KTIMLEV,ILBIAS)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)+ &
        & PEWBDFIFW(KSTEP,2,KTIMLEV,ILBIAS)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
    ENDIF
    IF (LLDOGMVS) THEN
      PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
        & PEWBDFIFW(KSTEP,1,KTIMLEV,ILBIAS)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
        & PEWBDFIFW(KSTEP,2,KTIMLEV,ILBIAS)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
    ENDIF
    IF (LLDOGFL) THEN
      PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
        & PEWBDFIFW(KSTEP,1,KTIMLEV,ILBIAS)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)+ &
        & PEWBDFIFW(KSTEP,2,KTIMLEV,ILBIAS)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
    ENDIF

  ELSE

    IF (LLDOGMV) THEN
      PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
        & PEWBDFIBW(KSTEP,1,KTIMLEV,ILBIAS)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)+ &
        & PEWBDFIBW(KSTEP,2,KTIMLEV,ILBIAS)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
    ENDIF
    IF (LLDOGMVS) THEN
      PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
        & PEWBDFIBW(KSTEP,1,KTIMLEV,ILBIAS)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
        & PEWBDFIBW(KSTEP,2,KTIMLEV,ILBIAS)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
    ENDIF
    IF (LLDOGFL) THEN
      PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
        & PEWBDFIBW(KSTEP,1,KTIMLEV,ILBIAS)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)+ &
        & PEWBDFIBW(KSTEP,2,KTIMLEV,ILBIAS)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
    ENDIF

  ENDIF

ELSE
!----------------------------------------------------------------------

!     2.     COMPUTE LARGE SCALE DATA FOR GMV
!            --------------------------------

  IF(LSPBDC) THEN
!$OMP parallel
!$OMP workshare
    SPA3BD(1:NFLEVL,1:NSPEC2,:)=&
     & PEWB(KSTEP,1,KTIMLEV)*SPA3CPL(1:NFLEVL,1:NSPEC2,:,1)+&
     & PEWB(KSTEP,2,KTIMLEV)*SPA3CPL(1:NFLEVL,1:NSPEC2,:,2)
    SPA1BD(1:NFLEVL,1:2)=&
     & PEWB(KSTEP,1,KTIMLEV)*SPA1CPL(1:NFLEVL,1:2,1)+&
     & PEWB(KSTEP,2,KTIMLEV)*SPA1CPL(1:NFLEVL,1:2,2)
!$OMP end workshare nowait
!$OMP end parallel
  ELSE
    IF (LLDOGMV) THEN
      IF (LDCCPL) THEN
!$OMP parallel
!$OMP workshare
        PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
          & PEWB(KSTEP,1,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)+ &
          & PEWB(KSTEP,2,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)+ &
          & PEWB(KSTEP,3,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)+ &
          & PEWB(KSTEP,4,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,4)
!$OMP end workshare nowait
!$OMP end parallel
      ELSEIF (LDQCPL) THEN
!$OMP parallel
!$OMP workshare
        PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
          & PEWB(KSTEP,1,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)+ &
          & PEWB(KSTEP,2,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)+ &
          & PEWB(KSTEP,3,1)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,3)
!$OMP end workshare nowait
!$OMP end parallel
      ELSE
        IF (LDTENC.AND.LDALLTC) THEN
!$OMP parallel
!$OMP workshare
         PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
           & PEWB(KSTEP,1,KTIMLEV)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)+ &
           & PEWB(KSTEP,2,KTIMLEV)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
!$OMP end workshare nowait
!$OMP end parallel
        ELSE
!$OMP parallel
!$OMP workshare
          PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
            & PEWB(KSTEP,1,KTIMLEV)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,1)+ &
            & PEWB(KSTEP,2,KTIMLEV)*PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,2)
!$OMP end workshare nowait
!$OMP end parallel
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
       & PEWB(KSTEP,1,KTIMLEV)*SPA2CPL(1:NSPEC2,:,1)+&
       & PEWB(KSTEP,2,KTIMLEV)*SPA2CPL(1:NSPEC2,:,2)
!$OMP end workshare nowait
!$OMP end parallel
    ELSE
      IF (LLDOGMVS) THEN
        IF (LDCCPL) THEN
!$OMP parallel
!$OMP workshare
          PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
            & PEWB(KSTEP,1,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
            & PEWB(KSTEP,2,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)+ &
            & PEWB(KSTEP,3,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)+ &
            & PEWB(KSTEP,4,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,4)
!$OMP end workshare nowait
!$OMP end parallel
        ELSEIF (LDQCPL) THEN
!$OMP parallel
!$OMP workshare
          PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
            & PEWB(KSTEP,1,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
            & PEWB(KSTEP,2,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)+ &
            & PEWB(KSTEP,3,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)
!$OMP end workshare nowait
!$OMP end parallel
        ELSE
          IF (LDTENC.AND.LDALLTC) THEN
            IF ((KSTEP==KNETLS1).AND.(KTIMLEV==9)) THEN
!$OMP parallel
!$OMP workshare
              PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
               & PEWB(KSTEP,1,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
               & PEWB(KSTEP,2,1)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,3)
!$OMP end workshare nowait
!$OMP end parallel
            ELSE
!$OMP parallel
!$OMP workshare
              PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
               & PEWB(KSTEP,1,KTIMLEV)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
               & PEWB(KSTEP,2,KTIMLEV)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
!$OMP end workshare nowait
!$OMP end parallel
            ENDIF
          ELSE
!$OMP parallel
!$OMP workshare
            PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)= &
              & PEWB(KSTEP,1,KTIMLEV)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,1)+ &
              & PEWB(KSTEP,2,KTIMLEV)*PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,2)
!$OMP end workshare nowait
!$OMP end parallel
          ENDIF
        ENDIF
      ENDIF
    ENDIF

!----------------------------------------------------------------------

!     4.     COMPUTE LARGE SCALE DATA FOR GFL
!            --------------------------------

    IF (LLDOGFL) THEN
      IF (LDCCPL) THEN
!$OMP parallel
!$OMP workshare
        PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
          & PEWB(KSTEP,1,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)+ &
          & PEWB(KSTEP,2,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)+ &
          & PEWB(KSTEP,3,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)+ &
          & PEWB(KSTEP,4,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,4)
!$OMP end workshare
!$OMP end parallel
      ELSEIF (LDQCPL) THEN
!$OMP parallel
!$OMP workshare
        PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
          & PEWB(KSTEP,1,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)+ &
          & PEWB(KSTEP,2,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)+ &
          & PEWB(KSTEP,3,1)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,3)
!$OMP end workshare
!$OMP end parallel
      ELSE
        IF (LDTENC.AND.LDALLTC) THEN
!$OMP parallel
!$OMP workshare
          PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
            & PEWB(KSTEP,1,KTIMLEV)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)+ &
            & PEWB(KSTEP,2,KTIMLEV)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
!$OMP end workshare
!$OMP end parallel
        ELSE
!$OMP parallel
!$OMP workshare
          PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
            & PEWB(KSTEP,1,KTIMLEV)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,1)+ &
            & PEWB(KSTEP,2,KTIMLEV)*PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,2)
!$OMP end workshare
!$OMP end parallel
        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF
!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2R',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2R
