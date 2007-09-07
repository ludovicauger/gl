SUBROUTINE GP_SSMI_INV

!*****GP_SSMI_INV* - RAIN ASSIMILATION - PUT SSMI OBS FROM GRID-POINT TO ODB for
!     1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     PURPOSE.
!     -------
!     PUT OUTPUT FROM ONEDVAR FROM GRID-POINT SPACE TO ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * GP_SSMI_INV()*  (FROM GP_MODEL)

!        Explicit arguments :
!        --------------------
!
!     AUTHOR: Deborah Salmond
!     DATE  : 02-04-2004

!     Modifications :
!     M.Hamrud      : 15-Mar-2005 New GOM structures
!     D.Salmond     :  1-Jul-2005 Bit reproducible OBS/GP matching
!     A.Geer        : 30-Mar-2006 Surf. wind analysis; fail codes changed
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMMP    , ONLY : MYPROC
USE YOMCT0   , ONLY : NPROC
USE YOMVAR   , ONLY : NUPTRA
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : NR1EVENT
USE YOMANCS  , ONLY : RMDI 
USE YOMLUN   , ONLY : NULOUT
USE YOMECTAB , ONLY : NTSLTOB,NTSLOTNOS
USE YOMGEM   , ONLY : NGPTOT
USE YOM_SSMI , ONLY : RAIN_1D_GP, RAIN_2DCHAN_GP,RAIN_2DLEV_GP,MID_GP, MIT_GP, &
                   & OB_COUNT, GP_COUNT, OB_JOBS, OB_FROM, OB_JROF_GP
USE YOMCOCTP , ONLY : NSATEM, NSSMI
USE YOM_PTR_SSMI  ,ONLY : MFLDS_1D,&
                   &      M_P0,M_T0,M_U10_FG,M_V10_FG,M_PS_FG,M_PC_FG,&
                   &      M_PS_AN,M_PC_AN,M_U10_AN,M_V10_AN,&
                   &      M_WV_FG,M_WV_AN,M_ER_FG,M_ER_AN,&
                   &      MFLDS_2DCHAN,&
                   &      M_TB_OB,M_TB_ER,M_TB_FG,M_TB_AN,&
                   &      M_TB_BI,M_TB_CO,&
                   &      M_SSMI_CHAN
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JOBS

REAL(KIND=JPRB),ALLOCATABLE :: ZRAIN_2DCHAN_OBS(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZRAIN_1D_OBS(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IIT_OBS(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IID_OBS(:)
INTEGER(KIND=JPIM) :: IOBSTYPE, ISENSOR, ICDTYP_TOVS
INTEGER(KIND=JPIM) :: IRET, IVNM, ICHAN, ITS, ILEN, JBODY, IBODY, ICH
INTEGER(KIND=JPIM) :: IMXBDY, IPROMBMP, INFO
INTEGER(KIND=JPIM),ALLOCATABLE :: ICMBDY(:)
INTEGER(KIND=JPIM) :: IODB_COUNT(NPROC)
INTEGER(KIND=JPIM) :: IODBTOTG,ITAG,IPROC
REAL(KIND=JPRB) :: ZINFO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gp_ssmi_igp2obs.intfb.h"
#include "gp_ssmi_gp2obs.intfb.h"
#include "fcobs.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('GP_SSMI_INV',0,ZHOOK_HANDLE)
ITS=NTSLOTNOS

IPROMBMP = NTSLTOB(ITS) ! IOBTOT

ALLOCATE(ZRAIN_2DCHAN_OBS(OB_COUNT(MYPROC),M_SSMI_CHAN,MFLDS_2DCHAN))
ALLOCATE(ZRAIN_1D_OBS(OB_COUNT(MYPROC),MFLDS_1D))
ALLOCATE(IIT_OBS(OB_COUNT(MYPROC)))
ALLOCATE(IID_OBS(OB_COUNT(MYPROC)))

IID_OBS=-1
ZRAIN_1D_OBS=0.0_JPRB
ZRAIN_2DCHAN_OBS=0.0_JPRB

! Transfer 1D-Var retrievals from grid-point to observation space
CALL GP_SSMI_IGP2OBS(MIT_GP,IIT_OBS)
CALL GP_SSMI_IGP2OBS(MID_GP,IID_OBS)
CALL GP_SSMI_GP2OBS(RAIN_2DCHAN_GP,ZRAIN_2DCHAN_OBS,M_SSMI_CHAN,MFLDS_2DCHAN)
CALL GP_SSMI_GP2OBS(RAIN_1D_GP,ZRAIN_1D_OBS,1,MFLDS_1D)

! Where an observation has no matching grid-point, set output
! failure code to 1.
WHERE (IID_OBS == -1) IID_OBS = 1

ICDTYP_TOVS= NSSMI
ISENSOR=6
IOBSTYPE=NSATEM

! Open ODB(ECMA) for input
CALL GETDB('GP_PUT_SSMI',0, ILEN, INFO, 0, ZINFO, 0, &
 & -1, ITS, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR)  

ALLOCATE(ICMBDY(ILEN))

DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
ENDDO

IMXBDY=MAXVAL(ICMBDY(1:ILEN))

! Count up successul observations, then the send totals to lead process 
! which will write all counts to log file.
IODB_COUNT=0
DO JOBS=1,OB_COUNT(MYPROC)
  IF(IID_OBS (JOBS) == 0)THEN
     IODB_COUNT(MYPROC)=IODB_COUNT(MYPROC)+1
  ENDIF
ENDDO
! Send to MYPROC = 1
ITAG=1
IF(MYPROC /= 1) THEN
  CALL MPL_SEND(IODB_COUNT(MYPROC),&
   & KDEST=1,KTAG=ITAG,CDSTRING='GP_SSMI_INV' )
ELSE
  DO IPROC=2,NPROC
    CALL MPL_RECV(IODB_COUNT(IPROC),&
     & KSOURCE=IPROC,KTAG=ITAG,CDSTRING='GP_SSMI_INV' )
  ENDDO
ENDIF
IF (MYPROC == 1) THEN
  IODBTOTG=SUM(IODB_COUNT)
  WRITE(NULOUT,*)'1D-VAR: ODB_COUNT',IODBTOTG,IODB_COUNT
ENDIF

DO JOBS=1,ILEN
  ! 1D-VAR q/c
  ROBHDR (JOBS,MDB1DFIN) = IID_OBS (JOBS)   ! Failure flag
  IF (IID_OBS (JOBS) /= 0) THEN
    ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
    ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT(16))
  ENDIF
  IF (IID_OBS (JOBS) /= 1) THEN
    ROBHDR (JOBS,MDB1DNIT) = IIT_OBS (JOBS)  ! No. of iterations
  ENDIF
ENDDO

! Transfer 1D-Var obs to ODB input arrays
DO JBODY=1,IMXBDY
  DO JOBS=1,ILEN

    IF (JBODY > ICMBDY(JOBS)) CYCLE
          
    ! Write 1D-Var output to ODB(ECMA) in all cases (succesful or not)
    ! where observation matched a grid point
    IF (IID_OBS (JOBS) /= 1) THEN       
        
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IVNM  = ROBODY(IBODY,MDBVNM)
 
      ! SFC & TCWV
      IF(IVNM == NVNUMB( 6)) THEN   
                       
        ! TCWV, FG
        ROBODY (IBODY,MDB1BPWS) = ZRAIN_1D_OBS(JOBS,M_WV_FG)     
       
        IF (IID_OBS (JOBS) == 0) THEN  
          ! sfc pressure
          ROBHDR (JOBS,MDB1BPS)  = ZRAIN_1D_OBS(JOBS,M_P0)
          ! skin temperature
          ROBHDR (JOBS,MDB1BSTS) = ZRAIN_1D_OBS(JOBS,M_T0) 
          ! u @ 10m FG
          ROBHDR (JOBS,MDB1BSUS(1)) = ZRAIN_1D_OBS(JOBS,M_U10_FG)
          ! v @ 10m FG
          ROBHDR (JOBS,MDB1BSVS(1)) = ZRAIN_1D_OBS(JOBS,M_V10_FG) 
          ! u @ 10m AN
          ROBHDR (JOBS,MDB1BSUS(2)) = ZRAIN_1D_OBS(JOBS,M_U10_AN)
          ! v @ 10m AN
          ROBHDR (JOBS,MDB1BSVS(2)) = ZRAIN_1D_OBS(JOBS,M_V10_AN) 
          ! strat. sfc precip
          ROBHDR (JOBS,MDB_PREC_ST_AT_SSMI (1))  &
                    &  = ZRAIN_1D_OBS(JOBS,M_PS_FG)        
          ! conv.  sfc precip
          ROBHDR (JOBS,MDB_PREC_CV_AT_SSMI (1))  &
                    &  = ZRAIN_1D_OBS(JOBS,M_PC_FG)
          ! strat. sfc precip
          ROBHDR (JOBS,MDB_PREC_ST_AT_SSMI (2))  &
                    &  = ZRAIN_1D_OBS(JOBS,M_PS_AN)
          ! conv.  sfc precip
          ROBHDR (JOBS,MDB_PREC_CV_AT_SSMI (2))  &
              &  = ZRAIN_1D_OBS(JOBS,M_PC_AN)
          ! TCWV, Observation
          ROBODY (IBODY,MDBVAR)   = ZRAIN_1D_OBS(JOBS,M_WV_AN) 
          ! TCWV, AN-Error
          ROBODY (IBODY,MDBFOE)   = ZRAIN_1D_OBS(JOBS,M_ER_AN)
          ROBODY (IBODY,MDBOER)   = ZRAIN_1D_OBS(JOBS,M_ER_AN)
          ! TCWV, FG-Error
          ROBODY (IBODY,MDB1DREP) = ZRAIN_1D_OBS(JOBS,M_ER_FG)
        ELSE 
          ! Failed retrievals may output any old junk: 
          ! Flag all as RMDI for the benefit of 
          ! obstat/src/obsread.F90 and
          ! ifs/pp_obs/hdepart.F90 which can otherwise crash
          ! sfc pressure
          ROBHDR (JOBS,MDB1BPS)  = RMDI
          ROBHDR (JOBS,MDB1BSTS) = RMDI
          ROBHDR (JOBS,MDB1BSUS(1)) = RMDI
          ROBHDR (JOBS,MDB1BSVS(1)) = RMDI
          ROBHDR (JOBS,MDB1BSUS(2)) = RMDI
          ROBHDR (JOBS,MDB1BSVS(2)) = RMDI
          ROBHDR (JOBS,MDB_PREC_ST_AT_SSMI (1)) = RMDI
          ROBHDR (JOBS,MDB_PREC_CV_AT_SSMI (1)) = RMDI
          ROBHDR (JOBS,MDB_PREC_ST_AT_SSMI (2)) = RMDI
          ROBHDR (JOBS,MDB_PREC_CV_AT_SSMI (2)) = RMDI
          ROBODY (IBODY,MDBVAR)   = RMDI 
          ROBODY (IBODY,MDBFOE)   = RMDI
          ROBODY (IBODY,MDBOER)   = RMDI
          ROBODY (IBODY,MDB1DREP) = RMDI
        ENDIF

      ! Brightness temperatures
      ELSEIF(IVNM == NVNUMB(50)) THEN
        ICHAN=ROBODY(IBODY,MDBPPP)
        DO ICH=1,M_SSMI_CHAN
          IF(ICHAN == ICH)THEN
            ! TB, Observation
            IF (IID_OBS (JOBS) == 0) THEN  
              ROBODY (IBODY,MDB_RAD_OBS_AT_SSMI_BODY)  &
                   & = ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_OB)
              ! TB, FG-Departure
              ROBODY (IBODY,MDB_RAD_FG_DEPAR_AT_SSMI_BODY)  &
                   & = ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_OB) &
                   & - ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_FG) & 
                   & - ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_BI)
              ! TB, AN-Departure
              ROBODY (IBODY,MDB_RAD_AN_DEPAR_AT_SSMI_BODY)   &
                   & = ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_OB) &
                   & - ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_AN) &    
                   & - ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_BI)
              ! TB, Observation error
              ROBODY (IBODY,MDB_RAD_OBS_ERR_AT_SSMI_BODY)    &
                   & = ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_ER)
              ! TB, Bias
              ROBODY (IBODY,MDB_RAD_BIAS_AT_SSMI_BODY)       &
                   & = ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_BI)
              ! Jo_1/Jo_n
              ROBODY (IBODY,MDB_RAD_COST_AT_SSMI_BODY)       &
                   & = ZRAIN_2DCHAN_OBS(JOBS,ICH,M_TB_CO)
            ELSE
              ROBODY (IBODY,MDB_RAD_OBS_AT_SSMI_BODY)        = RMDI
              ROBODY (IBODY,MDB_RAD_FG_DEPAR_AT_SSMI_BODY)   = RMDI
              ROBODY (IBODY,MDB_RAD_AN_DEPAR_AT_SSMI_BODY)   = RMDI
              ROBODY (IBODY,MDB_RAD_OBS_ERR_AT_SSMI_BODY)    = RMDI
              ROBODY (IBODY,MDB_RAD_BIAS_AT_SSMI_BODY)       = RMDI
              ROBODY (IBODY,MDB_RAD_COST_AT_SSMI_BODY)       = RMDI
            ENDIF
            EXIT
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDDO
ENDDO

! Write to ODB  
CALL PUTDB('GP_PUT_SSMI', NUPTRA, IRET, INFO, 0, ZINFO, 0)

DEALLOCATE(ZRAIN_2DCHAN_OBS)
DEALLOCATE(ZRAIN_1D_OBS)
DEALLOCATE(IIT_OBS)
DEALLOCATE(IID_OBS)

IF (ALLOCATED(RAIN_1D_GP)) DEALLOCATE(RAIN_1D_GP)
IF (ALLOCATED(RAIN_2DCHAN_GP)) DEALLOCATE(RAIN_2DCHAN_GP)
IF (ALLOCATED(RAIN_2DLEV_GP)) DEALLOCATE(RAIN_2DLEV_GP)
IF (ALLOCATED(MID_GP)) DEALLOCATE(MID_GP)
IF (ALLOCATED(MIT_GP)) DEALLOCATE(MIT_GP)

DEALLOCATE(OB_COUNT)
DEALLOCATE(GP_COUNT)
DEALLOCATE(OB_FROM)
DEALLOCATE(OB_JOBS)
DEALLOCATE(OB_JROF_GP)


IF (LHOOK) CALL DR_HOOK('GP_SSMI_INV',1,ZHOOK_HANDLE)

END SUBROUTINE GP_SSMI_INV
