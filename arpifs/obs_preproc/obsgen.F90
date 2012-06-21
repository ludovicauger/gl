SUBROUTINE OBSGEN

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM    ,ONLY : NPROMA, NGPBLKS
USE YOMCT0    ,ONLY : NSTOP
USE YOMGEM    ,ONLY : NGPTOT
USE YOMRIP    ,ONLY : NSSSSS
USE YOMDYN    ,ONLY : TSTEP
USE YOMLUN    ,ONLY : NULOUT
USE IOSTREAM  ,ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET, CLOSE_IOSTREAM, &
    &                 TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST
USE YOMSEKF   ,ONLY : NOBS_SEKF_T, NOBS_SEKF_H, NOBS_SEKF_T_MAX, NOBS_SEKF_H_MAX, &
    &                 T2M_OBS, T2M_FG, TD2M_OBS, TD2M_FG, &
    &                 VSM_FG_OBS_T, VSM_FG_OBS_H, T2M_FG_OBS_T, T2M_FG_OBS_H, &
    &                 TD2M_FG_OBS_T, TD2M_FG_OBS_H, VOL_SM_FG, N_SEKF_CV, &
    &                 NSLAY, &
    &                 NOBSTIME_ANAL, NOBS_TSTEP 

#ifdef DOC

!**** *OBSGEN*  - generate observations from the fist guess for SEKF testing

!     Purpose.
!     --------
!     (1) generate some observations
!     (2) trimm fg / perturbed fields

!**   Interface.
!     ----------
!        *CALL* *OBSGEN

!        Explicit arguments :	   None
!        --------------------

!        Implicit arguments :      None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Drusch  *ECMWF*

!     Modifications.
!     --------------
!
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB)    ::  ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZANA(:,:,:)

INTEGER(KIND=JPIM) :: JLENG, JBLOCK, JL, JKGLO
INTEGER(KIND=JPIM) :: JOBSTIM
INTEGER(KIND=JPIM) :: IOBSTIME, IMIN, JTST, IMODTIME, IHHMOD, IMMMOD
INTEGER(KIND=JPIM) :: IDIFF, IOBS_TSTEP 
INTEGER(KIND=JPIM) :: IFIELDS
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRIB2D(:)

TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST):: YL_IOREQUEST

CHARACTER(LEN = 22), ALLOCATABLE :: CL_OBSFILE(:)
CHARACTER(LEN = 22) :: CLF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSGEN',0,ZHOOK_HANDLE)

!     1.0 Initialize fields      ---------------------------------------

! Let us assume we run a 12-hour assimilation window with two sets of observations
! maximum ... NOBS_SEKF_T_MAX / NOBS_SEKF_H_MAX were set equal 2 in susekf.F90.
! This can be changed ...

NOBS_SEKF_T(:,:) = NOBS_SEKF_T_MAX
NOBS_SEKF_H(:,:) = NOBS_SEKF_H_MAX

!     2.0 Timestep vs 'real' observation time    ----------------------------

DO JOBSTIM = 1, NOBS_SEKF_T_MAX
  IOBSTIME = NOBSTIME_ANAL(JOBSTIM)
  IMIN = 1000.
  DO JTST = 0, NSTOP
    IMODTIME = NSSSSS + (JTST * TSTEP)
    IHHMOD = IMODTIME / 3600
    IMMMOD = ((NSSSSS+ (JTST * TSTEP)) - IHHMOD * 3600) / 60
    IF (IHHMOD >= 24) IHHMOD = IHHMOD - 24
    IMODTIME = IHHMOD * 100. + IMMMOD
    IDIFF = ABS(IMODTIME - IOBSTIME)
    IF (IDIFF < IMIN) THEN
      IMIN = IDIFF
      IOBS_TSTEP = JTST 
    ENDIF
  ENDDO
  NOBS_TSTEP(JOBSTIM) = IOBS_TSTEP
ENDDO

WRITE(NULOUT,*) 'NOBS_TSTEP(1):', NOBS_TSTEP(1)
WRITE(NULOUT,*) 'NOBS_TSTEP(2):', NOBS_TSTEP(2)

!     3.0 Get the observations  -----------------------------------------
! For testing the EKF generate observations for the SEKF test from the fg 
! fields. This will be changed ...

IFIELDS = 2

ALLOCATE(T2M_OBS(NPROMA,NGPBLKS,NOBS_SEKF_T_MAX))
ALLOCATE(TD2M_OBS(NPROMA,NGPBLKS,NOBS_SEKF_H_MAX))
ALLOCATE(CL_OBSFILE(NOBS_SEKF_T_MAX))
ALLOCATE(IGRIB2D(NOBS_SEKF_T_MAX))
ALLOCATE(ZANA(NGPTOT,IFIELDS,1))

T2M_OBS(:,:,:) = 0.0_JPRB
TD2M_OBS(:,:,:) = 0.0_JPRB
ZANA(:,:,:) = 0.0_JPRB

CL_OBSFILE(1) = 'ekf_t2m_an_1800.grib'
CL_OBSFILE(2) = 'ekf_t2m_an_0000.grib'

IGRIB2D(1) = 167
IGRIB2D(2) = 168

DO JOBSTIM = 1, NOBS_SEKF_T_MAX

  CLF = CL_OBSFILE(JOBSTIM)

  WRITE(NULOUT,*) 'CLF:', CLF

  CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLF),CDMODE='r',KIOMASTER=1)
  CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
   &   KGRIB2D=IGRIB2D(1:IFIELDS),KPROMA=NGPTOT)
  CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR3=ZANA(:,1:IFIELDS,:))
  CALL CLOSE_IOREQUEST(YL_IOREQUEST)
  CALL CLOSE_IOSTREAM(YL_IOSTREAM)

  DO JKGLO=1,NGPTOT,NPROMA
    JBLOCK=(JKGLO-1)/NPROMA + 1
    JLENG=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JL=1,JLENG
      T2M_OBS(JL,JBLOCK,JOBSTIM) = ZANA(JKGLO+JL-1,1,1)
      TD2M_OBS(JL,JBLOCK,JOBSTIM)= ZANA(JKGLO+JL-1,2,1)
    ENDDO
  ENDDO
ENDDO

DEALLOCATE(CL_OBSFILE)
DEALLOCATE(ZANA)
DEALLOCATE(IGRIB2D)

!     4.0 Assign the bg / perturbed fg data ---------------------------------

ALLOCATE(VSM_FG_OBS_T(NPROMA,NSLAY,NGPBLKS,NOBS_SEKF_T_MAX,N_SEKF_CV+1))
ALLOCATE(VSM_FG_OBS_H(NPROMA,NSLAY,NGPBLKS,NOBS_SEKF_H_MAX,N_SEKF_CV+1))
ALLOCATE(T2M_FG_OBS_T(NPROMA,NGPBLKS,NOBS_SEKF_T_MAX,N_SEKF_CV+1))
ALLOCATE(T2M_FG_OBS_H(NPROMA,NGPBLKS,NOBS_SEKF_H_MAX,N_SEKF_CV+1))
ALLOCATE(TD2M_FG_OBS_T(NPROMA,NGPBLKS,NOBS_SEKF_T_MAX,N_SEKF_CV+1))
ALLOCATE(TD2M_FG_OBS_H(NPROMA,NGPBLKS,NOBS_SEKF_H_MAX,N_SEKF_CV+1))

VSM_FG_OBS_T(:,:,:,:,:) = 0.
VSM_FG_OBS_H(:,:,:,:,:) = 0.
T2M_FG_OBS_T(:,:,:,:) = 0.
T2M_FG_OBS_H(:,:,:,:) = 0.
TD2M_FG_OBS_T(:,:,:,:) = 0.
TD2M_FG_OBS_H(:,:,:,:) = 0.

! store soil moisture at observation times
DO JOBSTIM = 1, NOBS_SEKF_T_MAX
  IOBS_TSTEP = NOBS_TSTEP(JOBSTIM)
  DO JKGLO=1,NGPTOT,NPROMA
    JBLOCK=(JKGLO-1)/NPROMA + 1
    JLENG=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JL=1,JLENG
      VSM_FG_OBS_T(JL,:,JBLOCK,JOBSTIM,:) = VOL_SM_FG(JL,:,JBLOCK,IOBS_TSTEP,:)
      VSM_FG_OBS_H(JL,:,JBLOCK,JOBSTIM,:) = VOL_SM_FG(JL,:,JBLOCK,IOBS_TSTEP,:)
    ENDDO
  ENDDO
ENDDO

! store screen level parameters at observation times
DO JOBSTIM = 1, NOBS_SEKF_T_MAX
  IOBS_TSTEP = NOBS_TSTEP(JOBSTIM)
  DO JKGLO=1,NGPTOT,NPROMA
    JBLOCK=(JKGLO-1)/NPROMA + 1
    JLENG=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JL=1,JLENG
      T2M_FG_OBS_T(JL,JBLOCK,JOBSTIM,:) = T2M_FG(JL,JBLOCK,IOBS_TSTEP,:)
      TD2M_FG_OBS_T(JL,JBLOCK,JOBSTIM,:)= TD2M_FG(JL,JBLOCK,IOBS_TSTEP,:)
      T2M_FG_OBS_H(JL,JBLOCK,JOBSTIM,:) = T2M_FG(JL,JBLOCK,IOBS_TSTEP,:)
      TD2M_FG_OBS_H(JL,JBLOCK,JOBSTIM,:)= TD2M_FG(JL,JBLOCK,IOBS_TSTEP,:)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSGEN',1,ZHOOK_HANDLE)
END SUBROUTINE OBSGEN
