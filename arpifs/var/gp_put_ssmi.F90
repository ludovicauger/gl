SUBROUTINE GP_PUT_SSMI (KSET, KTS, KLEN, KPROMBMP, K_SSMI_CHAN, KOBTOT, &
           &  KID_VAR, KIT_VAR, &
           &  PRAIN_1D_GOM, &
           &  PRAIN_2DLEV_GOM, PRAIN_2DCHAN_GOM)

!**** *GP_PUT_SSMI* - RAIN ASSIMILATION - PUT ONEDVAR OUTPUTS TO ODB for
!     1D-Var in clouds/precipitation for SSM/I radiances
 
!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     PURPOSE.
!     -------
!     PUT ONEDVAR OUTPUTS TO ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * GP_PUT_SSMI(..)

!        Explicit arguments :
!                            KSET - set number
!                            KTS - Timeslot
!                            KLEN - Number of obs in set
!                            KPROMBMP - number of obs. on my processor (NOBTOT)
!                            K_SSMI_CHAN - number of SSMI channels
!                            KOBTOT - Number of  observations
!                            KID_VAR - Q/C output
!                            KIT_VAR - Number of iterations
!                            PRAIN_1D_GOM - 1D output fields
!                            PRAIN_2DLEV_GOM - 2D output fields with levels
!                            PRAIN_2DCHAN_GOM - 2D output fields with channels


!     AUTHOR: Deborah Salmond
!     DATE  : 02-04-2004

!     Modifications :
!     M.Hamrud    : 15-Mar-2005 New GOM structures
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMVAR   , ONLY : NUPTRA
USE YOMDIM   , ONLY : NFLEVG
USE YOMVNMB  , ONLY : NVNUMB
USE YOMDB
USE YOMOBSET , ONLY : MTYPOB, MLNSET,MTSLSET
USE YOMTVRAD , ONLY : SATGRP_TABLE
USE YOMNMEV  , ONLY : NR1EVENT
USE YOMCOCTP , ONLY : NSSMI
USE YOMONEDVAR , ONLY : LERAIN_LEV
USE YOM_PTR_SSMI  ,ONLY : MFLDS_1D,&
                   &      M_P0,M_T0,M_U1,M_V1,M_PS_FG,M_PC_FG,M_PS_AN,M_PC_AN,&
                   &      M_WV_FG,M_WV_AN,M_ER_FG,M_ER_AN,&
                   &      MFLDS_2DLEV,&
                   &      M_P_FG,&
                   &      M_T_FG,M_Q_FG,M_R_FG,M_S_FG,M_W_FG,M_I_FG,M_C_FG,&
                   &      M_T_AN,M_Q_AN,M_R_AN,M_S_AN,M_W_AN,M_I_AN,M_C_AN,&
                   &      MFLDS_2DCHAN,&
                   &      M_TB_OB,M_TB_ER,M_TB_FG,M_TB_AN,M_TB_BI,M_TB_CO

IMPLICIT NONE

INTEGER (KIND=JPIM),INTENT(IN) :: KSET 
INTEGER (KIND=JPIM),INTENT(IN) :: KTS 
INTEGER (KIND=JPIM),INTENT(IN) :: KLEN 
INTEGER (KIND=JPIM),INTENT(IN) :: KPROMBMP 
INTEGER (KIND=JPIM),INTENT(IN) :: K_SSMI_CHAN 
INTEGER (KIND=JPIM),INTENT(IN) :: KOBTOT 

INTEGER (KIND=JPIM),INTENT(IN), DIMENSION (KOBTOT)             :: KID_VAR, KIT_VAR
REAL    (KIND=JPRB),INTENT(IN), DIMENSION (KOBTOT,MFLDS_1D)             :: PRAIN_1D_GOM
REAL    (KIND=JPRB),INTENT(IN), DIMENSION (NFLEVG     ,KOBTOT,MFLDS_2DLEV) :: PRAIN_2DLEV_GOM
REAL    (KIND=JPRB),INTENT(IN), DIMENSION (K_SSMI_CHAN,KOBTOT,MFLDS_2DCHAN) :: PRAIN_2DCHAN_GOM

INTEGER(KIND=JPIM) :: JOBS,IOBSTYPE,ITSLOT,ILEN,IPOSM
INTEGER(KIND=JPIM) :: IRET,INFO,IGRP,ISENSOR,INRCH,IBODY,IMXBDY,JBODY,ICDTYP_TOVS
INTEGER(KIND=JPIM) :: JCH, JLV, IVNM, ICHAN
INTEGER(KIND=JPIM), ALLOCATABLE :: ICMBDY(:)

REAL(KIND=JPRB) :: ZINFO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fcobs.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('GP_PUT_SSMI',0,ZHOOK_HANDLE)
ILEN=MLNSET(KSET)
ALLOCATE(ICMBDY(ILEN))

ITSLOT   = MTSLSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)


INRCH=SATGRP_TABLE(IGRP)%nrtchannels
ISENSOR=SATGRP_TABLE(IGRP)%sensor
ICDTYP_TOVS = SATGRP_TABLE(IGRP)%codetype
  
IF (ICDTYP_TOVS == NSSMI) THEN

  CALL GETDB('GP_PUT_SSMI',0, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR)  

  IF(IRET /= ILEN)THEN
    WRITE(0,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
    WRITE(0,*)' Expecting ',ILEN,', but got =',IRET
    CALL ABORTDB('GP_PUT_SSMI', 'INCONSISTENCIES FROM GETDB', IRET)
  ENDIF

  DO JOBS = 1,ILEN
    ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  ENDDO

  IMXBDY=MAXVAL(ICMBDY(1:ILEN))

  DO JBODY=1,IMXBDY
    DO JOBS=1,ILEN
     
!* 1D-VAR q/c
      IPOSM = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
      ROBHDR (JOBS,MDB1DFIN) = KID_VAR (IPOSM)           ! Failure flag
      IF (KID_VAR (IPOSM) /= 0) THEN       
        ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
        ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT(16))
      ELSE
        ROBHDR (JOBS,MDB1DNIT) = KIT_VAR (IPOSM)           ! No. of iterations
   
        IBODY = MLNKH2B(JOBS)+(JBODY-1)
        IVNM  = ROBODY(IBODY,MDBVNM)
 
!* SFC & TCWV
        IF (JBODY <= ICMBDY(JOBS)) THEN          
          IF(IVNM == NVNUMB( 6)) THEN
            ROBHDR (JOBS,MDB1BPS)  = PRAIN_1D_GOM(IPOSM,M_P0)        ! sfc pressure
            ROBHDR (JOBS,MDB1BSTS) = PRAIN_1D_GOM(IPOSM,M_T0)       ! skin temperature
            ROBHDR (JOBS,MDB1BSUS) = PRAIN_1D_GOM(IPOSM,M_U1)                               ! u @ 10m
            ROBHDR (JOBS,MDB1BSVS) = PRAIN_1D_GOM(IPOSM,M_V1)                               ! v @ 10m

            ROBHDR (JOBS,MDB_PREC_ST_AT_SSMI (1)) = PRAIN_1D_GOM(IPOSM,M_PS_FG)             ! strat. sfc precip
            ROBHDR (JOBS,MDB_PREC_CV_AT_SSMI (1)) = PRAIN_1D_GOM(IPOSM,M_PC_FG)             ! conv.  sfc precip
            ROBHDR (JOBS,MDB_PREC_ST_AT_SSMI (2)) = PRAIN_1D_GOM(IPOSM,M_PS_AN)             ! strat. sfc precip
            ROBHDR (JOBS,MDB_PREC_CV_AT_SSMI (2)) = PRAIN_1D_GOM(IPOSM,M_PC_AN)             ! conv.  sfc precip
    
            ROBODY (IBODY,MDBVAR)   = PRAIN_1D_GOM(IPOSM,M_WV_AN)                            ! TCWV, Observation
            ROBODY (IBODY,MDB1BPWS) = PRAIN_1D_GOM(IPOSM,M_WV_FG)                            ! TCWV, FG
            ROBODY (IBODY,MDB1DREP) = PRAIN_1D_GOM(IPOSM,M_ER_FG)                            ! TCWV, FG-Error
            ROBODY (IBODY,MDBFOE)   = PRAIN_1D_GOM(IPOSM,M_ER_AN)                            ! TCWV, AN-Error      
            ROBODY (IBODY,MDBOER)   = PRAIN_1D_GOM(IPOSM,M_ER_AN)

!* Profiles
          ELSEIF(IVNM == NVNUMB(70) .AND. LERAIN_LEV) THEN
            JLV = ROBODY (IBODY,MDBPPP)
      
            ROBODY (IBODY,MDB1DVPS) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_P_FG)                           ! p
!* FG        
            ROBODY (IBODY,MDB1DVBT) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_T_FG)                           ! t
            ROBODY (IBODY,MDB1DVBQ) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_Q_FG)                           ! q
            ROBODY (IBODY,MDB_RAIN_AT_SSMI_BODY (1)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_R_FG)          ! Rain
            ROBODY (IBODY,MDB_SNOW_AT_SSMI_BODY (1)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_S_FG)          ! Snow
            ROBODY (IBODY,MDB_CLW_AT_SSMI_BODY  (1)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_W_FG)          ! Cloud water
            ROBODY (IBODY,MDB_CIW_AT_SSMI_BODY  (1)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_I_FG)          ! Cloud ice
            ROBODY (IBODY,MDB_CC_AT_SSMI_BODY   (1)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_C_FG)          ! Cloud cover
!* AN        
            ROBODY (IBODY,MDB1DVAT) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_T_AN)                           ! t
            ROBODY (IBODY,MDB1DVAQ) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_Q_AN)                           ! q
            ROBODY (IBODY,MDB_RAIN_AT_SSMI_BODY (2)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_R_AN)          ! Rain
            ROBODY (IBODY,MDB_SNOW_AT_SSMI_BODY (2)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_S_AN)          ! Snow
            ROBODY (IBODY,MDB_CLW_AT_SSMI_BODY  (2)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_W_AN)          ! Cloud water
            ROBODY (IBODY,MDB_CIW_AT_SSMI_BODY  (2)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_I_AN)          ! Cloud ice
            ROBODY (IBODY,MDB_CC_AT_SSMI_BODY   (2)) = PRAIN_2DLEV_GOM(JLV,IPOSM,M_C_AN)          ! Cloud cover
!* Radiances
          ELSEIF(IVNM == NVNUMB(50)) THEN
            ICHAN=ROBODY(IBODY,MDBPPP)
            DO JCH=1,INRCH
              IF(ICHAN == SATGRP_TABLE(IGRP)%rtchan_list(JCH))THEN
                ROBODY (IBODY,MDB_RAD_OBS_AT_SSMI_BODY)      = PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_OB)     ! TB, Observation
                ROBODY (IBODY,MDB_RAD_FG_DEPAR_AT_SSMI_BODY) = PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_OB) &   ! TB, FG-Departure
                                                           & - PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_FG) & 
                                                           & - PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_BI)
                ROBODY (IBODY,MDB_RAD_AN_DEPAR_AT_SSMI_BODY) = PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_OB) &   ! TB, AN-Departure
                                                           & - PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_AN) &    
                                                           & - PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_BI)
                ROBODY (IBODY,MDB_RAD_OBS_ERR_AT_SSMI_BODY)  = PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_ER)     ! TB, Observation error
                ROBODY (IBODY,MDB_RAD_BIAS_AT_SSMI_BODY)     = PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_BI)     ! TB, Bias
                ROBODY (IBODY,MDB_RAD_COST_AT_SSMI_BODY)     = PRAIN_2DCHAN_GOM(JCH,IPOSM,M_TB_CO)     ! Jo_1/Jo_n
                EXIT
              ENDIF
            ENDDO
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  
  CALL PUTDB('GP_PUT_SSMI', NUPTRA, IRET, INFO, 0, ZINFO, 0)

ENDIF

DEALLOCATE(ICMBDY)

IF (LHOOK) CALL DR_HOOK('GP_PUT_SSMI',1,ZHOOK_HANDLE)

END SUBROUTINE GP_PUT_SSMI
