SUBROUTINE SUOBSCOR
!**** *SUOBSCOR*  - Initialize obs error correlation model

!     Purpose.
!     --------
!          Initialize obs error correlation model

!**   Interface.
!     ----------
!        *CALL* *SUOBSCOR

!     Method.
!     -------
!    We make a global view of observations, select correlated subsets
!    and setup correlation model. If required, a selected column
!    of the correlation matrix for each correlated block is
!    put to an odb auxilliary column for diagnostic purposes 

!     Author.
!     -------
!        Gabor Radnoti  *ECMWF*      

!     Modifications.
!     --------------
!        Original   : 2006-March-27

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARCMA    ,ONLY : JP_NUMEV
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULERR,NULOUT, NULTMP
USE YOMVAR   , ONLY : NUPTRA
USE YOMCOSJO , ONLY : NBCORBLK , OBSCOR_EIGVAL,  OBSCOR_TRUN, & 
 &   OBSCOR_SCALPR,LOBSCORDIAG,LPRINT_OBSCOR_MATR,LRANDOM_OBSCOR,NOVERTRUN,EIGMIN, &
 &   OBSLATDIAG, OBSLONDIAG, NRITZ_OBSCOR, OBSCOR_HOR_LSCALE, OBSCOR_P_UPPER, &
 &   OBSCOR_P_LOWER, OBSCOR_AUTO_COR,NOBSCOR_INLEVS, LOBSCOR_PS, LOBSCOR_SATOB, &
 &   LUV_OBSCOR, L3D_OBSCOR,L_OBSCOR_TIME_SEPAR,OBSHSCALE, OBSCOR_GRID_DEF, OBS_ARR_GL2, NMASK 
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMDYN   , ONLY : TSTEP
USE YOMCT0   , ONLY : NPROC, NSTART, NSTOP
USE YOMDIMO  , ONLY : NOBTOT   ,NACTIM
USE YOMCST   , ONLY : RA,RPI
USE YOMCOCTP , ONLY : NSYNOP, NSATOB
USE YOMANCS  , ONLY : NMDI, RMDI
USE YOMTVRAD , ONLY : SATOBGRP_TABLE, NSATOBGRP
USE MPL_MODULE
USE YOMDB
USE ecsort_mix   , ONLY : keysort
USE RANDOM_NUMBERS_MIX

IMPLICIT NONE
TYPE(randomNumberStream), ALLOCATABLE :: YL_RanNumStream(:)
INTEGER(KIND=JPIM), PARAMETER :: JPMAXCORBLK=2000
INTEGER(KIND=JPIM) :: INFO(1),IRETKODE,IRET,JOBS,JBODY,IMXBDY,ICMBDY(NOBTOT),IBODY,JEV,IPROC
INTEGER(KIND=JPIM) :: JMASK, ISUM(JPMAXCORBLK),IISUM,IOFF,IGLSUM(1),IDIMGL,IRITZ
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC),JROC,JJ,IEND,ISTA,J1,J2,JSAMPLE,IUV
INTEGER(KIND=JPIM) :: INDIC,IND_LAT,IND_LON,IND_TSLOT,IND_BODY,IND_PROC
INTEGER(KIND=JPIM) :: IND_PRES,IND_U_OR_V,INDDIAG(6),JDIAG,IDI,JGRP,III,I_MKEY_NUM,IDIAG
INTEGER(KIND=JPIM) :: ISEED,ITSLOT,ISTSLOT,JSLOT,JT,JLEV,JLAT,ISAMPLE_SIZE,IU,IV,JLON,IKEY,ILANMAX
INTEGER(KIND=JPIM) :: JACTIM, IACTIM
REAL(KIND=JPRB) :: ZINFO(1),ZDIST,ZDT,ZARG,ZDFIHALF,ZDLAMBHALF,ZFI1,ZFI2,ZCORDT,ZCORDX
REAL(KIND=JPRB) :: ZOBSCORTRUN,ZEPS,ZMAXDIF,ZMAXDIFINV,ZP,ZCORMAX,ZSELFCOR
REAL(KIND=JPRB) :: ZALPHA, ZNORM, ZPERTU, ZPERTV, Z_TSLOT_LEN,ZSCALP1,ZSCALP2,ZMIN,ZACT
REAL(KIND=JPRB), ALLOCATABLE :: ZLARR(:),ZLARR_GL(:),ZCORR(:,:),ZEIGVECS(:,:),ZEIGVALS(:),ZOBS(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCORR_APPROX_COL(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCORRINV(:,:),ZCORRINV_APPROX(:,:),ZEIGVECSDIA(:,:),ZEIGVALSDIA(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCORRINV1_APPROX(:,:),ZCORR_APPROX(:,:),ZCIA(:,:),ZA(:,:),ZAFULL(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGRIDL(:,:,:),ZGRIDL_TEST(:,:,:),ZSAMPLE(:),ZSAMPLE_TEST(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZAVG(:),ZSIG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGRIDG(:,:),ZGRIDG_TEST(:,:)
LOGICAL, ALLOCATABLE ::         LL_EXPL_COR(:), LLANCZOS_OBSCOR(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM), ALLOCATABLE :: I_MKEY(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ITO(:)
LOGICAL :: LLSKIP_PS,LLSKIP_SATOB, LLDIAGMIDDLE,LL_TESTADJ_INTERP_OBS,LLFIRST
LOGICAL :: LLDUM1,LLDUM2,LLDUM3
CHARACTER(LEN=6) :: CLTYPE
CHARACTER(LEN=4) :: CL4
INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
#include "gath_grid.h"
END INTERFACE
!#include "matrixin.intfb.h"
#include "eigenmd.intfb.h"
#include "abor1.intfb.h"
#include "setran.intfb.h"
#include "gen_corr_pert.intfb.h"
#include "interp_obs.intfb.h"
#include "interp_obsad.intfb.h"
#include "obscor_lanczos.intfb.h"
#include "suobscor_resol.intfb.h"
#include "openmp_obs.h"
IF (LHOOK) CALL DR_HOOK('SUOBSCOR',0,ZHOOK_HANDLE)

! 1. Get observations from odb
!    -------------------------

OPEN(UNIT=NULTMP,FORM='UNFORMATTED',FILE='obscor.aux.dat')
IF (NUPTRA == 0) THEN 
  CALL GETDB('SUOBSCOR', 0, IRETKODE, INFO, 1,ZINFO,0, &
   & -1, -1, -1, -1, -1, -1)
  IF (IRETKODE /= NOBTOT) THEN
    WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
    WRITE(NULERR,*)'Expecting NOBTOT=',NOBTOT,', but got =',IRETKODE
    CALL ABORTDB('SUOBSCOR','INCONSISTENCIES FROM GETDB',IRETKODE)
  ENDIF

  DO JOBS = 1,NOBTOT
    ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  ENDDO
  IMXBDY=MAXVAL(ICMBDY(1:IRETKODE))

! 2. Dividing observations into correlated blocks
!    --------------------------------------------
!    THIS IS THE SECTION TO BE EXTENDED WHEN 
!    NEW CORRELATED OBS_TYPE INTRODUCED...


  ISUM(:)=0
  IACTIM=NACTIM
  IF (L_OBSCOR_TIME_SEPAR) IACTIM=1
  DO JBODY=1,IMXBDY
    DO JOBS = 1,NOBTOT  
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1) 
      ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)=NMDI
      DO JEV=1,JP_NUMEV
        ROBODY(IBODY,MDB_OBSCOREV_AT_ERRSTAT(JEV))=RMDI
      ENDDO
!       Extra aux-tables are used for diagnostic purposes... 
      DO JDIAG=1,6
        IDI=3+JDIAG
        ROBODY(IBODY,MDB_AUX_AT_BODY(IDI))=RMDI
      ENDDO
!     Synop Ps: 
      NBCORBLK=1
!     If correlated Ps not wanted, LLSKIP_PS=true below (then mask value 1 will still
!     belong to Ps, but it will remain unfilled). Mask value 1 is reserved for explicitly
!     prescribed correlation function, ( e.g. Ps). IT is only for validation purposes for
!     strongly reduced data set.
      LLSKIP_PS=( ROBODY(IBODY,MDBVAR) == RMDI .OR. ROBHDR(JOBS,MDBLON) == RMDI .OR. &
      &           ROBHDR(JOBS,MDBLAT) == RMDI .OR. ROBODY(IBODY,MDBFOE) == RMDI ) 
      IF (.NOT. LOBSCOR_PS) LLSKIP_PS=.TRUE.
      IF (ROBHDR(JOBS,MDBOTP) == NSYNOP .AND. ROBODY(IBODY,MDBVNM) == NVNUMB(47) &
         & .AND. .NOT.LLSKIP_PS) THEN 
          ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)=NBCORBLK
          ISUM(NBCORBLK)=ISUM(NBCORBLK)+1 
      ENDIF
!     Satob winds:
!     If correlated SATOB winds not wanted,  LLSKIP_SATOB=true below...
      LLSKIP_SATOB= (ROBODY(IBODY,MDBVAR) == RMDI .OR. ROBHDR(JOBS,MDBLON) == RMDI .OR. &
      &           ROBHDR(JOBS,MDBLAT) == RMDI .OR. &
      &           ROBODY(IBODY,MDBFOE) == RMDI .OR. ROBODY(IBODY,MDBPPP) == RMDI)
      IF (.NOT. LOBSCOR_SATOB) LLSKIP_SATOB=.TRUE.
      DO JGRP=1,NSATOBGRP
        DO JACTIM=1,NACTIM/IACTIM
          NBCORBLK=NBCORBLK+1
          IF (NBCORBLK > JPMAXCORBLK) THEN
            WRITE(NULOUT,*) 'TOO MANY OBSCOR BLOCKS'
            CALL ABOR1('TOO MANY OBSCOR BLOCKS')
          ENDIF
          IF (ROBHDR(JOBS,MDBOTP) == NSATOB .AND. JGRP == ROBHDR(JOBS,MDB_AREATYPE_AT_HDR) .AND. &
          & (ROBODY(IBODY,MDBVNM) == NVNUMB(1) &
          & .OR.ROBODY(IBODY,MDBVNM) == NVNUMB(2))  .AND. .NOT.LLSKIP_SATOB) THEN 
           IF ( .NOT. L_OBSCOR_TIME_SEPAR .OR. (JACTIM == ROBHDR(JOBS,MDB_TIMESLOT_AT_TIMESLOT_INDEX))) THEN 
             ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)=NBCORBLK
             ISUM(NBCORBLK)=ISUM(NBCORBLK)+1
           ENDIF
          ENDIF 
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  ALLOCATE(OBSCOR_HOR_LSCALE(NBCORBLK))
  ALLOCATE(OBSCOR_P_UPPER(NBCORBLK))
  ALLOCATE(OBSCOR_P_LOWER(NBCORBLK))
  ALLOCATE(OBSCOR_AUTO_COR(NBCORBLK))
  ALLOCATE(NOBSCOR_INLEVS(NBCORBLK))
  ALLOCATE(LUV_OBSCOR(NBCORBLK))
  ALLOCATE(L3D_OBSCOR(NBCORBLK))
  ALLOCATE(LL_EXPL_COR(NBCORBLK))
  ALLOCATE(LLANCZOS_OBSCOR(NBCORBLK))
  DO JMASK=1,NBCORBLK
  ! the params below may depend on obs type/instrument
    OBSCOR_HOR_LSCALE(JMASK)= OBSHSCALE
    OBSCOR_P_UPPER(JMASK)       = 20000.0_JPRB    ! pressure (Pa) of upper level
    OBSCOR_P_LOWER(JMASK)       = 90000.0_JPRB    ! pressure (Pa) of lower level
    OBSCOR_AUTO_COR(JMASK)      = 2500.0_JPRB    !  decorrelation time coeff (sec)
    NOBSCOR_INLEVS(JMASK)       = 2              ! No. of vertical levels for interpolation
    IF (JMASK == 1) THEN
      LUV_OBSCOR(JMASK)=.FALSE. !e.g. Ps
      L3D_OBSCOR(JMASK)=.FALSE.
      LL_EXPL_COR(JMASK)=.TRUE. ! explicitly prescribed correlation model
    ELSE
      LUV_OBSCOR(JMASK)=.TRUE.  ! Satob wind
      L3D_OBSCOR(JMASK)=.TRUE.
      LL_EXPL_COR(JMASK)=.FALSE.
    ENDIF
  ENDDO
  LL_TESTADJ_INTERP_OBS=.TRUE. ! only for validation purposes (adjoint test of interpolator)
  ISAMPLE_SIZE=10000                ! Sample size for randomization

!   3. Preparations
!      ------------


!   Obs correlation model on T42 grid resolution

  CALL SUOBSCOR_RESOL(42)
  Z_TSLOT_LEN = REAL(NSTOP-NSTART,JPRB)*TSTEP/REAL(NACTIM-1,JPRB)
  ALLOCATE(OBSCOR_EIGVAL(JP_NUMEV,NBCORBLK))
  ALLOCATE(OBSCOR_TRUN(NBCORBLK))
  ALLOCATE(OBSCOR_SCALPR(JP_NUMEV,NBCORBLK))
  ALLOCATE(NRITZ_OBSCOR(NBCORBLK))
  NRITZ_OBSCOR(1:NBCORBLK)=JP_NUMEV/NOVERTRUN
  IF (NBCORBLK > 1) THEN
    ISEED=135797531
    ALLOCATE(YL_RanNumStream(1))
    CALL SETRAN(ISEED,YL_RanNumStream(1))
  ENDIF
!   obs characteristics to carry along for setting up correlations in a reproducible manner:
  IND_LAT=1
  IND_LON=2
  IND_TSLOT=3
  IND_BODY=4
  IND_PROC=5
! 
!   4. Processing correlated blocks
!    ----------------------------
! 
  LLFIRST=.TRUE.
  MASK_LOOP: DO JMASK=1,NBCORBLK

!   4.1 Correlation block dependent setup 
!     ---------------------------------


    IF (.NOT.LUV_OBSCOR(JMASK) .OR. LRANDOM_OBSCOR) THEN
      ILANMAX=JP_NUMEV
    ELSE
      ILANMAX=2*JP_NUMEV
    ENDIF
    LLANCZOS_OBSCOR(JMASK)=.NOT. (LRANDOM_OBSCOR .OR.LL_EXPL_COR(JMASK)) 
    INDIC=5 ! at least 5 indicators used
    IND_U_OR_V=-9999
    IND_PRES=-9999
!   jmask=1: Ps (only for validation purposes)
!   jmask=2...NBCORBLK : SATOB winds divided into groups, order: u,v(1),...,u,v(nsatobgrp)   
    IF (LUV_OBSCOR(JMASK)) THEN
      INDIC=INDIC+1 !u or v  
      IND_U_OR_V=INDIC
    ENDIF
    IF (L3D_OBSCOR(JMASK)) THEN
      INDIC=INDIC+1 !pressure of obs
      IND_PRES=INDIC
    ENDIF

!   4.2 Taking useful obs info out, gathering and ordering for reproducibility: all into OBS_ARR_GL2(:,:)
!       ----------------------------------------------------------------------------------------------

    IF (ALLOCATED(ZLARR)) DEALLOCATE(ZLARR)
    ALLOCATE(ZLARR(ISUM(JMASK)*INDIC))
    IGLSUM(1) = ISUM(JMASK)
    CALL MPL_ALLREDUCE(IGLSUM, 'SUM',CDSTRING='SUOBSCOR:')
    IDIMGL = IGLSUM(1)
    write(nulout,*) 'jmask,size=',jmask,IDIMGL,indic
    IF (ALLOCATED(ZLARR_GL)) DEALLOCATE(ZLARR_GL)
    ALLOCATE(ZLARR_GL(IDIMGL*INDIC))
    IRECVCOUNTS(:) = 0
    CALL MPL_ALLGATHERV(SIZE(ZLARR), IRECVCOUNTS,CDSTRING='SUOBSCOR:')
    IISUM=0
    DO JBODY=1,IMXBDY
      DO JOBS = 1,NOBTOT
        IF(JBODY > ICMBDY(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+(JBODY-1)
!       preventing idimgl <= jp_numev
        IF (IDIMGL <= ILANMAX .AND. NINT(ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)) == JMASK) THEN
           ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT) = NMDI
        ENDIF      
       IF ((LRANDOM_OBSCOR .AND. IDIMGL > 3*JP_NUMEV) .AND. &
       &  NINT(ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)) == JMASK) THEN
!          to avoid randomization and direct eigen calcul on too large matrices
           ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT) = NMDI
        ENDIF

        IF (NINT(ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)) == JMASK) THEN
          IISUM=IISUM+1
          IOFF=(IND_LAT-1)*ISUM(JMASK)
          ZLARR(IOFF+IISUM)=ROBHDR(JOBS,MDBLAT)
          IOFF=(IND_LON-1)*ISUM(JMASK)
          ZLARR(IOFF+IISUM)=ROBHDR(JOBS,MDBLON)
          ITSLOT = ROBHDR(JOBS,MDB_TIMESLOT_AT_TIMESLOT_INDEX)
          IOFF=(IND_TSLOT-1)*ISUM(JMASK)
          ZLARR(IOFF+IISUM)=ITSLOT
          IOFF=(IND_BODY-1)*ISUM(JMASK) 
          ZLARR(IOFF+IISUM)=IBODY
          IOFF=(IND_PROC-1)*ISUM(JMASK)
          ZLARR(IOFF+IISUM)=NPRCIDS(MYPROC)
          IF (LUV_OBSCOR(JMASK)) THEN
            IOFF=(IND_U_OR_V-1)*ISUM(JMASK)
            ZLARR(IOFF+IISUM)=ROBODY(IBODY,MDBVNM)      
          ENDIF
          IF (L3D_OBSCOR(JMASK)) THEN
            IOFF=(IND_PRES-1)*ISUM(JMASK)
            ZLARR(IOFF+IISUM)=ROBODY(IBODY,MDBPPP)
          ENDIF
        ENDIF
      ENDDO
    ENDDO
    IF (IDIMGL <= ILANMAX) THEN
       NRITZ_OBSCOR(JMASK)=0
       CYCLE MASK_LOOP 
    ENDIF
    IF (LRANDOM_OBSCOR .AND. IDIMGL > 3*JP_NUMEV) THEN
!   to avoid randomization and direct eigen calcul on too large matrices
       NRITZ_OBSCOR(JMASK)=0
       CYCLE MASK_LOOP
    ENDIF
    CALL MPL_ALLGATHERV(ZLARR, ZLARR_GL, IRECVCOUNTS,CDSTRING='SUOBSCOR:')    
    IF (ALLOCATED(ZLARR)) DEALLOCATE(ZLARR)
    ALLOCATE(OBS_ARR_GL2(IDIMGL,INDIC))
    JJ = 0
    IEND = 0
    DO JROC = 1,NPROC
      ISTA = IEND + 1
      IEND = IEND + IRECVCOUNTS(JROC)/INDIC
      DO J2 = 1, INDIC
        DO J1 = ISTA, IEND
          JJ = JJ + 1
          OBS_ARR_GL2(J1,J2) = ZLARR_GL(JJ)
        ENDDO
      ENDDO
    ENDDO
    I_MKEY_NUM=3 ! at least 3 indicators for unique ordering
    IF (LUV_OBSCOR(JMASK)) I_MKEY_NUM=I_MKEY_NUM+1 ! u or v
    IF (L3D_OBSCOR(JMASK)) I_MKEY_NUM=I_MKEY_NUM+1 ! pressure
    ALLOCATE(I_MKEY(I_MKEY_NUM))
    IKEY=0
    IF (LUV_OBSCOR(JMASK)) THEN
      IKEY=IKEY+1
      I_MKEY(IKEY)=IND_U_OR_V   ! u or v (e.g. for satob winds)
    ENDIF
    IF (L3D_OBSCOR(JMASK)) THEN
      IKEY=IKEY+1
      I_MKEY(IKEY)=IND_PRES
    ENDIF
    IKEY=IKEY+1
    I_MKEY(IKEY)=IND_LAT    !latitude
    IKEY=IKEY+1
    I_MKEY(IKEY)=IND_LON    !longitude
    IKEY=IKEY+1
    I_MKEY(IKEY)=IND_TSLOT   !time-slot No.
    CALL KEYSORT(IRET, OBS_ARR_GL2, IDIMGL, MULTIKEY=I_MKEY)
!   check if U set matches V set: 
    IF (LUV_OBSCOR(JMASK)) THEN
      DO J1=1,IDIMGL/2
        IF ( OBS_ARR_GL2(J1,IND_U_OR_V) /= NVNUMB(1)) THEN
          WRITE(NULERR,*) 'index<=idimgl/2 wind U is not U'
          CALL ABOR1('index<=idimgl/2 wind U is not U')      
        ENDIF
        IF ( OBS_ARR_GL2(IDIMGL/2+J1,IND_U_OR_V) /= NVNUMB(2)) THEN
          WRITE(NULERR,*) 'index>idimgl/2 wind-V is not V'
          CALL ABOR1('index>idimgl/2 wind-V is not V')      
        ENDIF
        IF (OBS_ARR_GL2(J1,IND_LAT) /= OBS_ARR_GL2(IDIMGL/2+J1,IND_LAT)) THEN
          WRITE(NULERR,*) 'latitude mismatch in wind U-V',OBS_ARR_GL2(J1,IND_LAT),OBS_ARR_GL2(IDIMGL/2+J1,IND_LAT)
          CALL ABOR1('latitude mismatch in wind U-V')
        ENDIF
        IF (OBS_ARR_GL2(J1,IND_LON) /= OBS_ARR_GL2(IDIMGL/2+J1,IND_LON)) THEN
          WRITE(NULERR,*) 'longitude mismatch in wind U-V',OBS_ARR_GL2(J1,IND_LON),OBS_ARR_GL2(IDIMGL/2+J1,IND_LON)
          CALL ABOR1('longitude mismatch in wind U-V')
        ENDIF
        IF (L3D_OBSCOR(JMASK)) THEN 
          IF (OBS_ARR_GL2(J1,IND_PRES) /= OBS_ARR_GL2(IDIMGL/2+J1,IND_PRES)) THEN
            WRITE(NULERR,*) 'pressure mismatch in wind U-V',OBS_ARR_GL2(J1,IND_PRES),OBS_ARR_GL2(IDIMGL/2+J1,IND_PRES)
            CALL ABOR1('pressure mismatch in wind U-V')
          ENDIF
        ENDIF
        IF (OBS_ARR_GL2(J1,IND_TSLOT) /= OBS_ARR_GL2(IDIMGL/2+J1,IND_TSLOT)) THEN
          WRITE(NULERR,*) 'timeslot mismatch in wind U-V',OBS_ARR_GL2(J1,IND_TSLOT),OBS_ARR_GL2(IDIMGL/2+J1,IND_TSLOT)
          CALL ABOR1('timeslot mismatch in wind U-V')
        ENDIF
      ENDDO
    ENDIF
    if (myproc == 1) then
      write(cl4,'(I4.4)') JMASK
      open(unit=nultmp,file='obspoints.dump'//cl4)
      do jdiag=1,idimgl
        write(nultmp,'(7(F12.2,1x))') OBS_ARR_GL2(jdiag,:)
      enddo
      close(nultmp)
    endif
    IF (ALLOCATED(I_MKEY)) DEALLOCATE(I_MKEY) 
    IF (ALLOCATED(ZLARR_GL)) DEALLOCATE(ZLARR_GL)

!   4.3 Computing correlations and eigen-vectors
!       ----------------------------------------

    IF (LL_EXPL_COR(JMASK) .OR. LRANDOM_OBSCOR) THEN
      ALLOCATE(ZCORR(IDIMGL,IDIMGL)) 
      ALLOCATE(ZEIGVECS(IDIMGL,IDIMGL))
      ALLOCATE(ZEIGVALS(IDIMGL))
    ELSEIF (LLANCZOS_OBSCOR(JMASK)) THEN
      ALLOCATE(ZEIGVECS(IDIMGL,ILANMAX))
      ALLOCATE(ZEIGVALS(ILANMAX))
    ELSE
      WRITE(NULERR,*) 'non-existant obs err correlation type'
      CALL ABOR1('non-existant obs err correlation type')
    ENDIF
    IF (LL_EXPL_COR(JMASK)) THEN
!   4.3.1  JMASK=1--->Ps (only for test purposes): explicitly prescribed corr. matrix, eig.-sys. by EIGENMD
!          -----------------------------------------------------------------------------------------------

!     For Ps we prescribe the correlation matrix explicitly: R=R(dr,dt) 
      DO J1=1,IDIMGL
        ZCORR(J1,J1)=1._JPRB
        DO J2=1,J1-1
          ZFI1=OBS_ARR_GL2(J1,IND_LAT)
          ZFI2=OBS_ARR_GL2(J2,IND_LAT)
          ZDFIHALF=(ZFI2-ZFI1)/2._JPRB
          ZDLAMBHALF=(OBS_ARR_GL2(J2,IND_LON)-OBS_ARR_GL2(J1,IND_LON))/2._JPRB
          ZARG=SQRT(  SIN(ZDFIHALF)**2 + COS(ZFI1)*COS(ZFI2)*SIN(ZDLAMBHALF)**2  )
          ZDIST=RA*ASIN(ZARG)
          ZDT=Z_TSLOT_LEN * ( OBS_ARR_GL2(J2,IND_TSLOT)-OBS_ARR_GL2(J1,IND_TSLOT) ) 
          ZCORDT=EXP( -(ZDT**2)/(OBSCOR_AUTO_COR(JMASK)**2) )
          ZCORDX=EXP( -(ZDIST**2)/(OBSCOR_HOR_LSCALE(JMASK)**2) )
          ZCORR(J1,J2)=(1._JPRB-EIGMIN)*ZCORDT*ZCORDX
          ZCORR(J2,J1)=ZCORR(J1,J2)
        ENDDO
      ENDDO
      CALL EIGENMD(ZCORR,ZEIGVECS,ZEIGVALS,IDIMGL,lldum1,lldum2,lldum3)

!   4.3.2 Correlations by randomization, eig.-sys. by EIGENMD
!         ---------------------------------------------------

    ELSEIF (LRANDOM_OBSCOR) THEN
!    For SATOB winds we may use randomization:  
      ALLOCATE(ZSAMPLE(IDIMGL))
      ZSAMPLE(1:IDIMGL)=999999._JPRB
      ALLOCATE(ZAVG(IDIMGL))
      ALLOCATE(ZSIG(IDIMGL,IDIMGL))
      ZAVG(:)=0.0_JPRB
      ZSIG(:,:)=0.0_JPRB
      IF (LUV_OBSCOR(JMASK)) THEN
        IUV=2
        CLTYPE='ROTUV'
      ELSE
        CLTYPE='SCALAR'      
        IUV=1
      ENDIF 
      DO JSAMPLE=1,ISAMPLE_SIZE
            ALLOCATE(ZGRIDL(OBSCOR_GRID_DEF%NGPTOT,IACTIM*NOBSCOR_INLEVS(JMASK)*IUV,1))
            CALL GEN_CORR_PERT (ZGRIDL,OBSCOR_HOR_LSCALE(JMASK),TRIM(CLTYPE), &
            & YDSTREAM=YL_RanNumStream(1),LD_USE_REDUCED_RESOL=.TRUE.)
            IF (L3D_OBSCOR(JMASK)) THEN
              CALL INTERP_OBS(JMASK,ZGRIDL,OBS_ARR_GL2(1:IDIMGL/IUV,IND_LAT),OBS_ARR_GL2(1:IDIMGL/IUV,IND_LON), &
               & OBS_ARR_GL2(1:IDIMGL/IUV,IND_TSLOT),ZSAMPLE,IDIMGL/IUV,NOBSCOR_INLEVS(JMASK),IUV, &          
               & PPRES=OBS_ARR_GL2(1:IDIMGL/IUV,IND_PRES))
            ELSE
              CALL INTERP_OBS(JMASK,ZGRIDL,OBS_ARR_GL2(1:IDIMGL/IUV,IND_LAT),OBS_ARR_GL2(1:IDIMGL/IUV,IND_LON), &
               & OBS_ARR_GL2(1:IDIMGL/IUV,IND_TSLOT),ZSAMPLE,IDIMGL/IUV,NOBSCOR_INLEVS(JMASK),IUV)
            ENDIF
            DEALLOCATE(ZGRIDL)
            DO J1=1,IDIMGL
              ZAVG(J1)=ZAVG(J1)+(ZSAMPLE(J1)-ZAVG(J1))/REAL(JSAMPLE,JPRB)
              DO J2=1,J1
                ZSIG(J1,J2)=ZSIG(J1,J2)+(ZSAMPLE(J1)*ZSAMPLE(J2)-ZSIG(J1,J2))/REAL(JSAMPLE,JPRB)
              ENDDO
            ENDDO
      ENDDO    !JSAMPLE
      DO J1=1,IDIMGL
        ZCORR(J1,J1)=1._JPRB
        DO J2=1,J1-1
          ZCORR(J1,J2)=(ZSIG(J1,J2)-ZAVG(J1)*ZAVG(J2))/SQRT( (ZSIG(J1,J1)-ZAVG(J1)**2)*(ZSIG(J2,J2)-ZAVG(J2)**2) )
          ZCORR(J1,J2)=(1._JPRB-EIGMIN)*ZCORR(J1,J2)
          ZCORR(J2,J1)=ZCORR(J1,J2) 
        ENDDO
      ENDDO
      DEALLOCATE(ZSIG)
      DEALLOCATE(ZAVG)
      CALL EIGENMD(ZCORR,ZEIGVECS,ZEIGVALS,IDIMGL,lldum1,lldum2,lldum3)

!   4.3.3 Correlations as a sequence of linear transf-s (convolution), eig.-sys. by Lanczos alg.
!         ---------------------------------------------------------------------------------------

    ELSEIF (LLANCZOS_OBSCOR(JMASK)) THEN
!     for SATOB winds we may use Lanczos algorithm
      IF (LUV_OBSCOR(JMASK)) THEN
        IUV=2
        CLTYPE='ROTUV'
      ELSE
        CLTYPE='SCALAR'
        IUV=1
      ENDIF
      IF (LL_TESTADJ_INTERP_OBS .AND. LLFIRST) THEN
        ALLOCATE(ZGRIDL(OBSCOR_GRID_DEF%NGPTOT,IACTIM*NOBSCOR_INLEVS(JMASK)*IUV,1))
        ALLOCATE(ZGRIDL_TEST(OBSCOR_GRID_DEF%NGPTOT,IACTIM*NOBSCOR_INLEVS(JMASK)*IUV,1))
        ALLOCATE(ZSAMPLE(IDIMGL))
        ALLOCATE(ZSAMPLE_TEST(IDIMGL))
        ALLOCATE(ZGRIDG(OBSCOR_GRID_DEF%NGPTOTG,IACTIM*NOBSCOR_INLEVS(JMASK)*IUV))
        ALLOCATE(ZGRIDG_TEST(OBSCOR_GRID_DEF%NGPTOTG,IACTIM*NOBSCOR_INLEVS(JMASK)*IUV))
        CALL GAUSSIAN_DISTRIBUTION(ZSAMPLE_TEST,YL_RanNumStream(1))
        ALLOCATE(ITO(IACTIM*NOBSCOR_INLEVS(JMASK)*IUV))
        ITO(:)=1
        ZSAMPLE(:)=999999._JPRB
        CALL GEN_CORR_PERT (ZGRIDL,OBSCOR_HOR_LSCALE(JMASK),TRIM(CLTYPE), &
             & YL_RanNumStream(1),LD_USE_REDUCED_RESOL=.TRUE.)
        IF (L3D_OBSCOR(JMASK)) THEN
          CALL INTERP_OBS(JMASK,ZGRIDL,OBS_ARR_GL2(1:IDIMGL/IUV,IND_LAT),OBS_ARR_GL2(1:IDIMGL/IUV,IND_LON), &
             & OBS_ARR_GL2(1:IDIMGL/IUV,IND_TSLOT), &
             & ZSAMPLE,IDIMGL/IUV,NOBSCOR_INLEVS(JMASK),IUV, &
             & PPRES=OBS_ARR_GL2(1:IDIMGL/IUV,IND_PRES))
          CALL INTERP_OBSAD(JMASK,ZGRIDL_TEST,OBS_ARR_GL2(1:IDIMGL/IUV,IND_LAT),OBS_ARR_GL2(1:IDIMGL/IUV,IND_LON), &
             & OBS_ARR_GL2(1:IDIMGL/IUV,IND_TSLOT), &
             & ZSAMPLE_TEST,IDIMGL/IUV,NOBSCOR_INLEVS(JMASK),IUV, &
             & PPRES=OBS_ARR_GL2(1:IDIMGL/IUV,IND_PRES))
        ELSE
          CALL INTERP_OBS(JMASK,ZGRIDL,OBS_ARR_GL2(1:IDIMGL/IUV,IND_LAT),OBS_ARR_GL2(1:IDIMGL/IUV,IND_LON), &
             & OBS_ARR_GL2(1:IDIMGL/IUV,IND_TSLOT), &
             & ZSAMPLE,IDIMGL/IUV,NOBSCOR_INLEVS(JMASK),IUV)
          CALL INTERP_OBSAD(JMASK,ZGRIDL_TEST,OBS_ARR_GL2(1:IDIMGL/IUV,IND_LAT),OBS_ARR_GL2(1:IDIMGL/IUV,IND_LON), &
             & OBS_ARR_GL2(1:IDIMGL/IUV,IND_TSLOT), &
             & ZSAMPLE_TEST,IDIMGL/IUV,NOBSCOR_INLEVS(JMASK),IUV)
        ENDIF
        CALL GATH_GRID(PGPG=ZGRIDG_TEST,KFGATHG=IACTIM*NOBSCOR_INLEVS(JMASK)*IUV, &
        & KTO=ITO,KRESOL=OBSCOR_GRID_DEF%NRESOL_ID,PGP=ZGRIDL_TEST)
        CALL GATH_GRID(PGPG=ZGRIDG,KFGATHG=IACTIM*NOBSCOR_INLEVS(JMASK)*IUV, &
        & KTO=ITO,KRESOL=OBSCOR_GRID_DEF%NRESOL_ID,PGP=ZGRIDL)
        IF (MYPROC == 1) THEN
           ZSCALP1=0._JPRB
           DO J1=1,IDIMGL
             ZSCALP1=ZSCALP1+ZSAMPLE(J1)*ZSAMPLE_TEST(J1)
           ENDDO
           ZSCALP2=0._JPRB
           DO J1=1,OBSCOR_GRID_DEF%NGPTOTG
           DO J2=1,IACTIM*NOBSCOR_INLEVS(JMASK)*IUV
             ZSCALP2=ZSCALP2+ZGRIDG(J1,J2)*ZGRIDG_TEST(J1,J2)
           ENDDO
           ENDDO
           WRITE(NULOUT,*) 'TEST OF ADJOINT OF INTERP_OBS'
           WRITE(NULOUT,*) ' JMASK= ',JMASK
           WRITE(NULOUT,*) ' <Lx,y>= ',ZSCALP1
           WRITE(NULOUT,*) ' <x,L*y>= ',ZSCALP2
        ENDIF
        DEALLOCATE(ZGRIDL)
        DEALLOCATE(ZGRIDL_TEST)
        DEALLOCATE(ZSAMPLE)
        DEALLOCATE(ZSAMPLE_TEST)
        DEALLOCATE(ZGRIDG)
        DEALLOCATE(ZGRIDG_TEST)
        DEALLOCATE(ITO)
        LLFIRST=.FALSE.
      ENDIF
      NMASK=JMASK
      CALL OBSCOR_LANCZOS( &
      & ZEIGVECS,ZEIGVALS,IRITZ,ILANMAX,YL_RanNumStream(1))
      WRITE(NULOUT,*) 'NUMBER OF ACCEPTED RITZ VALUES AT JMASK=',JMASK,'IS ',IRITZ
      NRITZ_OBSCOR(JMASK)=MIN(IRITZ,NRITZ_OBSCOR(JMASK)) 
      ZEIGVALS(1:NRITZ_OBSCOR(JMASK))=EIGMIN+(1.0_JPRB-EIGMIN)*ZEIGVALS(1:NRITZ_OBSCOR(JMASK))
    ELSE
      WRITE(NULERR,*) 'non-existant obs err correlation type'
      CALL ABOR1('non-existant obs err correlation type')
    ENDIF        ! (not LL_EXPL_COR and not LRANDOM_OBSCOR)

!   4.4 Save eigen-sys to odb + to module variables
!     -------------------------------------------
    DO J1=1,IDIMGL
        IPROC=NINT(OBS_ARR_GL2(J1,IND_PROC))
        IF (NPRCIDS(MYPROC) == IPROC) THEN
          IBODY=OBS_ARR_GL2(J1,IND_BODY)
          DO JEV=1,NRITZ_OBSCOR(JMASK)
            ROBODY(IBODY,MDB_OBSCOREV_AT_ERRSTAT(JEV))=ZEIGVECS(J1,JEV)
          ENDDO
        ENDIF
    ENDDO
!   check if eigen vector completely set for the given block
    DO JBODY=1,IMXBDY
      DO JOBS = 1,NOBTOT
        IF(JBODY > ICMBDY(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+(JBODY-1)
        IF (ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT) == JMASK .AND. &
         & ROBODY(IBODY,MDB_OBSCOREV_AT_ERRSTAT(1)) == RMDI) CALL ABOR1('SUOBSCOR: missing eigenvector component')
      ENDDO
    ENDDO
    DO JEV=1,NRITZ_OBSCOR(JMASK)
      OBSCOR_EIGVAL(JEV,JMASK)=ZEIGVALS(JEV)
    ENDDO
    WRITE(NULOUT,*) ' Eigenvalues of obs corr matrix at JMASK=',JMASK,':',OBSCOR_EIGVAL(1:NRITZ_OBSCOR(JMASK),JMASK)
    OBSCOR_TRUN(JMASK)=( REAL(IDIMGL,JPRB)-SUM(ZEIGVALS(1:NRITZ_OBSCOR(JMASK))) )/REAL(IDIMGL-NRITZ_OBSCOR(JMASK),JPRB)

!   4.5 Diagnostics---> Print-outs + some obs error matrix columns into odb aux columns+etc in cases
!     --------------------------------------------------------------------------------------------

    WRITE(NULOUT,*) 'EIGENVALUES AT OBSERVATION MASK VALUE ',JMASK,'ARE: ',ZEIGVALS
    WRITE(NULOUT,*) 'NUMBER OF USED EIGENVECTORS AT OBSERVATION MASK VALUE ',JMASK,'IS: ',NRITZ_OBSCOR(JMASK)
    WRITE(NULOUT,*) 'SUM OF USED EIGENVALUES AT OBSERVATION MASK VALUE ',JMASK,'IS: ',SUM(ZEIGVALS(1:NRITZ_OBSCOR(JMASK)))
    WRITE(NULOUT,*) 'CONDITION NUMBER AT OBSERVATION MASK VALUE ',JMASK,'IS: ',ZEIGVALS(1)/ZEIGVALS(NRITZ_OBSCOR(JMASK))
    WRITE(NULOUT,*) 'OBSCORTRUN AT OBSERVATION MASK VALUE ',JMASK,'IS: ',OBSCOR_TRUN(JMASK)
    IF (LOBSCORDIAG) THEN
      LLDIAGMIDDLE=.FALSE.
      IF (OBSLATDIAG == 0._JPRB .AND. OBSLONDIAG == 0._JPRB .OR. LLANCZOS_OBSCOR(JMASK)) LLDIAGMIDDLE=.TRUE.
      INDDIAG=999999
      IF (LLANCZOS_OBSCOR(JMASK)) THEN
        IDIAG=4
!       4 out of the 6 free odb aux words are used for diagnosing different matrix columns   
      ELSE
        IDIAG=1
!       the remaining 6 odb aux words are used for other diagnostics (see further down in the code...)
      ENDIF
      IF (LLDIAGMIDDLE) THEN
!   obs-corr diagnostics at the "central" observation point, U in case of winds
         OBSLATDIAG=(180._JPRB/RPI)*SUM(OBS_ARR_GL2(1:IDIMGL,IND_LAT))/REAL(IDIMGL,JPRB)
         OBSLONDIAG=(180._JPRB/RPI)*SUM(OBS_ARR_GL2(1:IDIMGL,IND_LON))/REAL(IDIMGL,JPRB)
      ENDIF
      ZMIN=999999._JPRB
      DO J1=1,IDIMGL
          ZACT=SQRT( (OBS_ARR_GL2(J1,IND_LON)-OBSLONDIAG*RPI/180._JPRB)**2+ &
          &    (OBS_ARR_GL2(J1,IND_LAT)-OBSLATDIAG*RPI/180._JPRB)**2 )
          IF (ZACT < ZMIN-0.00001_JPRB) THEN
             ZMIN=ZACT
             INDDIAG(1)=J1
          ENDIF
      ENDDO
      IF (LLANCZOS_OBSCOR(JMASK)) THEN
!     the second diagnostic point is the closest point to the North Pole and it is U in case of winds
         ZMIN=999999._JPRB
         DO J1=1,IDIMGL
           ZACT=RPI/2._JPRB-OBS_ARR_GL2(J1,IND_LAT)
           IF (ZACT < ZMIN-0.00001_JPRB) THEN
              ZMIN=ZACT
              INDDIAG(2)=J1
           ENDIF
         ENDDO
!   the other four diagnostic points are random-like (taking care that some are u some are v
!   in case of wind observations by taking 2 indices from first half, 2 from second)
         DO JDIAG=3,IDIAG
           INDDIAG(JDIAG)=(JDIAG-2)*IDIMGL/(IDIAG-1)
         ENDDO
      ENDIF
      IF (ANY(INDDIAG(1:IDIAG) == 999999)) THEN
        WRITE(NULERR,*) ' Searching for obs corr diagnostic points failed'
        CALL ABOR1(' Searching for obs corr diagnostic points failed')
      ENDIF 
      DO JDIAG=1,IDIAG
        WRITE(NULOUT,*) 'OBS MASK, LATDIAG, LONDIAG', &
         & JMASK,OBS_ARR_GL2(INDDIAG(JDIAG),IND_LAT)*180._JPRB/RPI, &
         & OBS_ARR_GL2(INDDIAG(JDIAG),IND_LON)*180._JPRB/RPI
      ENDDO
    ENDIF
    IF (LOBSCORDIAG .AND. (LL_EXPL_COR(JMASK) .OR. LRANDOM_OBSCOR)) THEN 
      zeps = 100.0_JPRB * TINY (1.0_JPRB)
      ALLOCATE(ZCORRINV(IDIMGL,IDIMGL))
      ALLOCATE(ZCORRINV_APPROX(IDIMGL,IDIMGL))
      ALLOCATE(ZCORR_APPROX(IDIMGL,IDIMGL))
      ALLOCATE(ZCORRINV1_APPROX(IDIMGL,IDIMGL))
      ALLOCATE(ZCIA(IDIMGL,IDIMGL))
      ALLOCATE(ZA(IDIMGL,IDIMGL))
      ALLOCATE(ZAFULL(IDIMGL,IDIMGL))
      ZCORRINV(:,:)=ZCORR(:,:) 
!rg-tmp    CALL MATRIXIN ("CHOLESKI", LPRINT_OBSCOR_MATR, ZCORRINV(:,:) , IDIMGL, IDIMGL, ZEPS)
    ENDIF
    IF (LOBSCORDIAG .AND. (LL_EXPL_COR(JMASK) .OR. LRANDOM_OBSCOR)) THEN 
      ZOBSCORTRUN=OBSCOR_TRUN(JMASK)
      ZCORRINV_APPROX(:,:)=0._JPRB
      ZCIA(:,:)=0._JPRB
      ZCORR_APPROX(:,:)=0._JPRB
      ZA(:,:)=0._JPRB
      ZAFULL(:,:)=0._JPRB
      DO J1=1,IDIMGL
        ZCORRINV_APPROX(J1,J1)=1._JPRB/ZOBSCORTRUN
        ZCIA(J1,J1)=1._JPRB/ZOBSCORTRUN
        ZCORR_APPROX(J1,J1)=ZOBSCORTRUN
      ENDDO    
      DO JEV=1,NRITZ_OBSCOR(JMASK)
        DO J1=1,IDIMGL
          DO J2=1,IDIMGL
           ZCORRINV_APPROX(J1,J2) = ZCORRINV_APPROX(J1,J2) + (1._JPRB/ZEIGVALS(JEV)-1._JPRB/ZOBSCORTRUN)* &
           & ZEIGVECS(J1,JEV)*ZEIGVECS(J2,JEV)
           ZCIA(J1,J2) = ZCIA(J1,J2)-1._JPRB/ZOBSCORTRUN* &
           & ZEIGVECS(J1,JEV)*ZEIGVECS(J2,JEV)
           ZCORR_APPROX(J1,J2) = ZCORR_APPROX(J1,J2) + (ZEIGVALS(JEV)-ZOBSCORTRUN)* &
           & ZEIGVECS(J1,JEV)*ZEIGVECS(J2,JEV)
           ZA(J1,J2)=ZA(J1,J2)+ZEIGVECS(J1,JEV)*ZEIGVECS(J2,JEV)
          ENDDO
       ENDDO
      ENDDO   
      ALLOCATE(ZEIGVECSDIA(IDIMGL,IDIMGL))
      ALLOCATE(ZEIGVALSDIA(IDIMGL))
      CALL EIGENMD(ZCORR_APPROX,ZEIGVECSDIA,ZEIGVALSDIA,IDIMGL,lldum1,lldum2,lldum3)
      WRITE(NULOUT,*) 'eigvals of ZCORR_APPROX',ZEIGVALSDIA 
      CALL EIGENMD(ZCORRINV_APPROX,ZEIGVECSDIA,ZEIGVALSDIA,IDIMGL,lldum1,lldum2,lldum3)
      WRITE(NULOUT,*) 'eigvals of ZCORRINV_APPROX',ZEIGVALSDIA
      ZAFULL(:,:)=ZA(:,:)
      DO JEV=NRITZ_OBSCOR(JMASK)+1,IDIMGL
        DO J1=1,IDIMGL
          DO J2=1,IDIMGL
           ZAFULL(J1,J2)=ZAFULL(J1,J2)+ZEIGVECS(J1,JEV)*ZEIGVECS(J2,JEV)
          ENDDO
       ENDDO
      ENDDO    
      ZMAXDIF=MAXVAL( ABS(ZCORR_APPROX(:,:)-ZCORR(:,:)) )
      IF (LPRINT_OBSCOR_MATR) THEN
        WRITE(NULOUT,*) 'za:'
        DO J1=1,IDIMGL
         WRITE(NULOUT,*) 'row: ',j1
         WRITE(NULOUT,'(10(10f8.5,//))') za(j1,1:idimgl)
        ENDDO
        WRITE(NULOUT,*) 'zafull:'
        DO J1=1,IDIMGL
         WRITE(NULOUT,*) 'row: ',j1
         WRITE(NULOUT,'(10(10f8.5,//))') zafull(j1,1:idimgl)
        ENDDO
        WRITE(NULOUT,*) 'zcorr:'
        DO J1=1,IDIMGL 
         WRITE(NULOUT,*) 'row: ',j1
         WRITE(NULOUT,'(10(10f8.5,//))') zcorr(j1,1:idimgl)
        ENDDO
        WRITE(NULOUT,*) 'zcorr_approx:'
        DO J1=1,IDIMGL
         WRITE(NULOUT,*) 'row: ',j1
         WRITE(NULOUT,'(10(10f8.5,//))') zcorr_approx(j1,1:idimgl)
        ENDDO
        WRITE(NULOUT,*) 'zcia:'
        DO J1=1,IDIMGL
         WRITE(NULOUT,*) 'row: ',j1
         WRITE(NULOUT,'(10(10f12.5,//))') zcia(j1,1:idimgl)
        ENDDO 
      ENDIF
      ZCORRINV1_APPROX(:,:)=ZCORR_APPROX(:,:)
!rg-tmp    CALL MATRIXIN("CHOLESKI", LPRINT_OBSCOR_MATR, ZCORRINV1_APPROX(:,:) , IDIMGL, IDIMGL, ZEPS)
      DO J1=1,IDIMGL
         IPROC=OBS_ARR_GL2(J1,IND_PROC)
         IF (NPRCIDS(MYPROC) == IPROC) THEN
          IBODY=OBS_ARR_GL2(J1,IND_BODY)
          
!         prescribed correlation:
          ROBODY(IBODY,MDB_AUX_AT_BODY(4))=ZCORR_APPROX(J1,INDDIAG(1))
!         correlation retrieved from EV decomposition:
          ROBODY(IBODY,MDB_AUX_AT_BODY(5))=ZCORR(J1,INDDIAG(1))
!         inverse correlation by inverting prescribed correlation:
!rg-tmp          ROBODY(IBODY,MDB_AUX_AT_BODY(6))=ZCORRINV(J1,INDDIAG(1))
                 ROBODY(IBODY,MDB_AUX_AT_BODY(6))=RMDI
!         inverse correlation retrieved from EV-s:
          ROBODY(IBODY,MDB_AUX_AT_BODY(7))=ZCORRINV_APPROX(J1,INDDIAG(1))
!         inverse correlation by inverting correlation matrix of EV decomposition:
!rg-tmp          ROBODY(IBODY,MDB_AUX_AT_BODY(8))=ZCORRINV1_APPROX(J1,INDDIAG(1))
                 ROBODY(IBODY,MDB_AUX_AT_BODY(8))=RMDI
         ENDIF
      ENDDO
      DEALLOCATE(ZCORRINV)
      DEALLOCATE(ZCORRINV_APPROX)
      DEALLOCATE(ZCORR_APPROX)
      DEALLOCATE(ZCORRINV1_APPROX)
      DEALLOCATE(ZEIGVECSDIA)
      DEALLOCATE(ZEIGVALSDIA)
      DEALLOCATE(ZCIA)
      DEALLOCATE(ZA)
      DEALLOCATE(ZAFULL)
    ELSEIF (LOBSCORDIAG .AND. LLANCZOS_OBSCOR(JMASK)) THEN
      ZOBSCORTRUN=OBSCOR_TRUN(JMASK)
      ALLOCATE(ZCORR_APPROX_COL(IDIMGL))
      DO JDIAG=1,IDIAG
        ZCORR_APPROX_COL(:)=0._JPRB
        ZCORR_APPROX_COL(INDDIAG(JDIAG))=ZOBSCORTRUN
        DO JEV=1,NRITZ_OBSCOR(JMASK)
          DO J1=1,IDIMGL
            ZCORR_APPROX_COL(J1)=ZCORR_APPROX_COL(J1)+(ZEIGVALS(JEV)-ZOBSCORTRUN)* &
            &  ZEIGVECS(J1,JEV)*ZEIGVECS(INDDIAG(JDIAG),JEV)
          ENDDO
        ENDDO
        DO J1=1,IDIMGL
          IPROC=OBS_ARR_GL2(J1,IND_PROC)
          IBODY=OBS_ARR_GL2(J1,IND_BODY)
          IF (NPRCIDS(MYPROC) == IPROC) THEN
            ROBODY(IBODY,MDB_AUX_AT_BODY(3+JDIAG))=ZCORR_APPROX_COL(J1)
          ENDIF
        ENDDO
      ENDDO  !jdiag
!     write max of each column to odb (should be 1.0, but it is not due to truncation)
      DO JDIAG=1,IDIMGL
        ZCORR_APPROX_COL(:)=0._JPRB    
        ZCORR_APPROX_COL(JDIAG)=ZOBSCORTRUN
        DO JEV=1,NRITZ_OBSCOR(JMASK)
          DO J1=1,IDIMGL 
            ZCORR_APPROX_COL(J1)=ZCORR_APPROX_COL(J1)+(ZEIGVALS(JEV)-ZOBSCORTRUN)* &
            &  ZEIGVECS(J1,JEV)*ZEIGVECS(JDIAG,JEV)
          ENDDO
        ENDDO
        zcormax=maxval(ZCORR_APPROX_COL(1:IDIMGL)) 
!   hopefully zcormax=zselfcor
        zselfcor=ZCORR_APPROX_COL(JDIAG)
        IPROC=OBS_ARR_GL2(JDIAG,IND_PROC)  
        IBODY=OBS_ARR_GL2(JDIAG,IND_BODY)
        IF (NPRCIDS(MYPROC) == IPROC) THEN
            ROBODY(IBODY,MDB_AUX_AT_BODY(3+IDIAG+1))=zcormax
            ROBODY(IBODY,MDB_AUX_AT_BODY(3+IDIAG+2))=zselfcor
        ENDIF
      ENDDO  !jdiag
!xxxx    
      DEALLOCATE(ZCORR_APPROX_COL)
    ENDIF  ! LOBSCORDIAG
    IF (ALLOCATED(ZCORR)) DEALLOCATE(ZCORR)
    IF (ALLOCATED(OBS_ARR_GL2)) DEALLOCATE(OBS_ARR_GL2)
    IF (ALLOCATED(ZSAMPLE)) DEALLOCATE(ZSAMPLE)
    IF (ALLOCATED(ZEIGVECS)) DEALLOCATE(ZEIGVECS)
    IF (ALLOCATED(ZEIGVALS)) DEALLOCATE(ZEIGVALS)
  ENDDO MASK_LOOP
  DEALLOCATE(LUV_OBSCOR)
  DEALLOCATE(L3D_OBSCOR)
  DEALLOCATE(LL_EXPL_COR)
  DEALLOCATE(LLANCZOS_OBSCOR)
  DEALLOCATE(OBSCOR_HOR_LSCALE)
  DEALLOCATE(OBSCOR_P_UPPER)
  DEALLOCATE(OBSCOR_P_LOWER)
  DEALLOCATE(OBSCOR_AUTO_COR)
  DEALLOCATE(NOBSCOR_INLEVS)

!   5. Update odb with obs corr info
!    -----------------------------

  CALL PUTDB('SUOBSCOR', 0, IRETKODE, INFO, 0,ZINFO,0)
  OPEN(UNIT=NULTMP,FORM='UNFORMATTED',FILE='obscor.aux.dat')
  WRITE(NULTMP) NBCORBLK
  WRITE(NULTMP) OBSCOR_EIGVAL
  WRITE(NULTMP) NRITZ_OBSCOR
  WRITE(NULTMP) OBSCOR_TRUN 
ELSE      ! NUPTRA>0: eigen-vectors in ccma, the rest from obscor.aux.dat
  OPEN(UNIT=NULTMP,FORM='UNFORMATTED',FILE='obscor.aux.dat')
  READ(NULTMP) NBCORBLK
  ALLOCATE(OBSCOR_EIGVAL(JP_NUMEV,NBCORBLK))
  ALLOCATE(OBSCOR_TRUN(NBCORBLK))
  ALLOCATE(OBSCOR_SCALPR(JP_NUMEV,NBCORBLK))
  ALLOCATE(NRITZ_OBSCOR(NBCORBLK))
  READ(NULTMP) OBSCOR_EIGVAL
  READ(NULTMP) NRITZ_OBSCOR
  READ(NULTMP) OBSCOR_TRUN
ENDIF
CLOSE(NULTMP)
IF (LHOOK) CALL DR_HOOK('SUOBSCOR',1,ZHOOK_HANDLE)
END SUBROUTINE SUOBSCOR
