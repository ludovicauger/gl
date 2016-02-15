SUBROUTINE ESC2R(KLON,KFLEV,KSWAP,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,KTIMLEV, &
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
!        KSWAP        : swap number (?)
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
!      R. El Khatib 18-Mar-2015 Substantial rewrite for optimization
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KSWAP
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
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGMVCPL(KLON,KFLEV,KDIMCPL_GMV,KSWAP)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGMVSCPL(KLON,KDIMCPL_GMVS,KSWAP)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PGFLCPL(KLON,KFLEV,KDIMCPL_GFL,KSWAP)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GMV(KLON,KFLEV,KDIMCPL_GMV)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GMVS(KLON,KDIMCPL_GMVS)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PGT3GFL(KLON,KFLEV,KDIMCPL_GFL)

!----------------------------------------------------------------------


INTEGER(KIND=JPIM) :: ILBIAS, JLON, JLEV, JFLD
REAL(KIND=JPRB) :: Z1, Z2, Z1S, Z2S, Z3, Z4
LOGICAL :: LLDOGMV,LLDOGMVS,LLDOGFL,LLDFISTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2R',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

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

!     2.     COUPLING
!            --------

IF (LDCCPL.AND..NOT.LLDFISTEP) THEN

! Cubic coupling 

  IF (KSWAP < 4) CALL ABOR1('ESC2R : KSWAP TOO SMALL FOR CUBIC COUPLING')
  Z1=PEWB(KSTEP,1,1)
  Z2=PEWB(KSTEP,2,1)
  Z3=PEWB(KSTEP,3,1)
  Z4=PEWB(KSTEP,4,1)

  IF (LLDOGMV) THEN
!$OMP PARALLEL DO COLLAPSE(2)
    DO JFLD=1,KDIMCPL_GMV
      DO JLEV=1,KFLEV
        DO JLON=1,KLON
          PGT3GMV(JLON,JLEV,JFLD)= &
           & Z1*PGMVCPL(JLON,JLEV,JFLD,1)+Z2*PGMVCPL(JLON,JLEV,JFLD,2)+ &
           & Z3*PGMVCPL(JLON,JLEV,JFLD,3)+Z4*PGMVCPL(JLON,JLEV,JFLD,4)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LLDOGMVS) THEN
!$OMP PARALLEL DO IF(KDIMCPL_GMVS > 1)
    DO JFLD=1,KDIMCPL_GMVS
      DO JLON=1,KLON
        PGT3GMVS(JLON,JFLD)= &
         & Z1*PGMVSCPL(JLON,JFLD,1)+Z2*PGMVSCPL(JLON,JFLD,2)+ &
         & Z3*PGMVSCPL(JLON,JFLD,3)+Z4*PGMVSCPL(JLON,JFLD,4)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LLDOGFL) THEN
!$OMP PARALLEL DO COLLAPSE(2)
    DO JFLD=1,KDIMCPL_GFL
      DO JLEV=1,KFLEV
        DO JLON=1,KLON
          PGT3GFL(JLON,JLEV,JFLD)= &
           & Z1*PGFLCPL(JLON,JLEV,JFLD,1)+Z2*PGFLCPL(JLON,JLEV,JFLD,2)+ &
           & Z3*PGFLCPL(JLON,JLEV,JFLD,3)+Z4*PGFLCPL(JLON,JLEV,JFLD,4)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

ELSEIF(LDQCPL.AND..NOT.LLDFISTEP) THEN

! Quadratic coupling 

  IF (KSWAP < 3) CALL ABOR1('ESC2R : KSWAP TOO SMALL FOR QUADRATIC COUPLING')
  Z1=PEWB(KSTEP,1,1)
  Z2=PEWB(KSTEP,2,1)
  Z3=PEWB(KSTEP,3,1)

  IF (LLDOGMV) THEN
!$OMP PARALLEL DO COLLAPSE(2)
    DO JFLD=1,KDIMCPL_GMV
      DO JLEV=1,KFLEV
        DO JLON=1,KLON
          PGT3GMV(JLON,JLEV,JFLD)= &
           & Z1*PGMVCPL(JLON,JLEV,JFLD,1)+Z2*PGMVCPL(JLON,JLEV,JFLD,2)+Z3*PGMVCPL(JLON,JLEV,JFLD,3)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LLDOGMVS) THEN
!$OMP PARALLEL DO IF(KDIMCPL_GMVS > 1)
    DO JFLD=1,KDIMCPL_GMVS
      DO JLON=1,KLON
        PGT3GMVS(JLON,JFLD)= &
         & Z1*PGMVSCPL(JLON,JFLD,1)+Z2*PGMVSCPL(JLON,JFLD,2)+Z3*PGMVSCPL(JLON,JFLD,3)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LLDOGFL) THEN
!$OMP PARALLEL DO COLLAPSE(2)
    DO JFLD=1,KDIMCPL_GFL
      DO JLEV=1,KFLEV
        DO JLON=1,KLON
          PGT3GFL(JLON,JLEV,JFLD)= &
           & Z1*PGFLCPL(JLON,JLEV,JFLD,1)+Z2*PGFLCPL(JLON,JLEV,JFLD,2)+Z3*PGFLCPL(JLON,JLEV,JFLD,3)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

ELSE

! Linear coupling 

  IF (KSWAP < 2) CALL ABOR1('ESC2R : KSWAP TOO SMALL FOR LINEAR COUPLING')
  IF (LLDFISTEP) THEN
    IF (PTSTEP>0.0_JPRB) THEN
      Z1=PEWBDFIFW(KSTEP,1,KTIMLEV,ILBIAS)
      Z2=PEWBDFIFW(KSTEP,2,KTIMLEV,ILBIAS)
    ELSE
      Z1=PEWBDFIBW(KSTEP,1,KTIMLEV,ILBIAS)
      Z2=PEWBDFIBW(KSTEP,2,KTIMLEV,ILBIAS)
    ENDIF
    Z1S=Z1
    Z2S=Z2
  ELSE
    Z1=PEWB(KSTEP,1,KTIMLEV)
    Z2=PEWB(KSTEP,2,KTIMLEV)
    IF (LDTENC.AND.LDALLTC.AND.((KSTEP==KNETLS1).AND.(KTIMLEV==9))) THEN
      Z1S=PEWB(KSTEP,1,1)
      Z2S=PEWB(KSTEP,2,1)
    ELSE
      Z1S=Z1
      Z2S=Z2
    ENDIF
  ENDIF

  IF (LLDOGMV) THEN
!$OMP PARALLEL DO COLLAPSE(2)
    DO JFLD=1,KDIMCPL_GMV
      DO JLEV=1,KFLEV
        DO JLON=1,KLON
          PGT3GMV(JLON,JLEV,JFLD)=Z1*PGMVCPL(JLON,JLEV,JFLD,1)+Z2*PGMVCPL(JLON,JLEV,JFLD,2)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LLDOGMVS) THEN
!$OMP PARALLEL DO IF(KDIMCPL_GMVS > 1)
    DO JFLD=1,KDIMCPL_GMVS
      DO JLON=1,KLON
        PGT3GMVS(JLON,JFLD)=Z1S*PGMVSCPL(JLON,JFLD,1)+Z2S*PGMVSCPL(JLON,JFLD,2)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LLDOGFL) THEN
!$OMP PARALLEL DO COLLAPSE(2)
    DO JFLD=1,KDIMCPL_GFL
      DO JLEV=1,KFLEV
        DO JLON=1,KLON
          PGT3GFL(JLON,JLEV,JFLD)=Z1*PGFLCPL(JLON,JLEV,JFLD,1)+Z2*PGFLCPL(JLON,JLEV,JFLD,2)
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESC2R',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2R
