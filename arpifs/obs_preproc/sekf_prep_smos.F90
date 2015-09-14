SUBROUTINE SEKF_PREP_SMOS(YDDIM)

!**** *SEKF_PREP_SMOS*  - match SMOS soil moisture 'observations' with the corresponding model time step

!     Purpose.
!     --------
!     (1) extract SMOS observed radiances from ODB and collocate them with model time steps,
!         SMOS obs are already collocated to the model grid points. So need to do it again.
!         For that only observations flagged as active need to be retrieved.
!
!     (2) Correct SMOS brightness temperatures observations by applying
!         a linear transformation. The transformation parameters are computed offline by 
!         matching the cdf of SMOS observations to the cdf of a CMEM climatology. 


!**   Interface.
!     ----------
!        *CALL* *SEKF_PREP_SMOS

!     Explicit arguments :           None
!     --------------------

!     Implicit arguments :      None
!     --------------------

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
!        J. Munoz Sabater  *ECMWF*

!     Modifications.
!     --------------
!         2011-August - J. Munoz Sabater - Optimize code per chunks and clean it 
!         2012-April  - J. Munoz Sabater - Add cdf matching for active observations
!         K. Yessad (July 2014): Move some variables.
!         2012-Dec    - J. Munoz Sabater - Adapt to use different parameters per pol and angle
!         2015-Feb    - J. Munoz Sabater - Allow different angles for monitoring and assimilation
!         O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!
!     ------------------------------------------------------------------

USE YOMDIM  , ONLY : TDIM
USE PARKIND1 ,ONLY : JPIM ,JPRB
USE YOMHOOK  ,ONLY : LHOOK,  DR_HOOK
USE YOMRIP   ,ONLY : YRRIP
USE YOMLUN   ,ONLY : NULOUT, NULERR
USE YOMDB
USE YOMANCS  ,ONLY : RMDI, NMDI, RADIANS, RDEGREES 
USE YOMCST   ,ONLY : RPI
USE YOMSMOS  ,ONLY : NSMOS_ANG, DELTA_ANG, NSMOS_MAX, NPOL_MAX,  NANG_MAX,&
                     &ASMOS, BSMOS, ILONE, ZLAT0, ZLATI0
USE YOMSEKF  ,ONLY : NOBS_SMOS,&
                &  YLSMOSOBS
!USE odb_module

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM)              :: JBLOCK, JL, JOBS, IROF
INTEGER(KIND=JPIM)              :: II, JJ, IND
INTEGER(KIND=JPIM)              :: INFO(0), ILEN
INTEGER(KIND=JPIM)              :: IRET
INTEGER(KIND=JPIM)              :: IMSTP
INTEGER(KIND=JPIM)              :: IPOL, IANG, ISMOSPOL
REAL(KIND=JPRB)                 :: ZSMOSANG
REAL(KIND=JPRB)                 :: ZOBS_LAT, ZOBS_LON
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
REAL(KIND=JPRB)                 :: ZINFO(1)
REAL(KIND=JPRB)                 :: ZOBSBC
REAL(KIND=JPRB)                 :: KANG_MIN, KANG_MAX
!REAL(KIND=JPRB)                 :: smos_min_ang, smos_max_ang

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
!#include "getactivedb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SEKF_PREP_SMOS',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NSTART=>YRRIP%NSTART, NSTOP=>YRRIP%NSTOP)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) 'START SEKF_PREP_SMOS'


!*     0.0 Set up
!*

! Allocate and initialize arrays
  ALLOCATE(NOBS_SMOS(NPROMA,NGPBLKS))
  ALLOCATE(YLSMOSOBS(NPROMA,NGPBLKS,NSMOS_MAX))

  NOBS_SMOS(:,:) = 0_JPIM
  YLSMOSOBS(:,:,:)%ZOBS=RMDI
  YLSMOSOBS(:,:,:)%ZOBSBC=RMDI
  YLSMOSOBS(:,:,:)%ISTEP=NMDI
  YLSMOSOBS(:,:,:)%IPOL=NMDI
  YLSMOSOBS(:,:,:)%ZANG=RMDI
  YLSMOSOBS(:,:,:)%ZOERR=RMDI

  WRITE(NULOUT,*) 'sekf_prep_smos: size nobs_smos= ',SIZE(NOBS_SMOS),NPROMA,NGPBLKS

    !h=getactivedb()

    KANG_MIN = MINVAL(NSMOS_ANG) - DELTA_ANG
    WRITE(NULOUT,*) "*****min angle for assimilation is=",KANG_MIN
    !old_smos_min = ODB_setval(h,'$smos_min_ang',smos_min_ang,viewname='robody_smos_sekf')
    KANG_MAX = MAXVAL(NSMOS_ANG) + DELTA_ANG
    WRITE(NULOUT,*) "*****max angle for assimilation is=",KANG_MAX
    !old_smos_max = ODB_setval(h,'$smos_max_ang',smos_max_ang,viewname='robody_smos_sekf')
    
    CALL GETDB('SMOS_SEKF',1, ILEN, INFO, 0, ZINFO, 0, &
               & -1, -1, -1, -1, -1, -1, KANG_MIN=KANG_MIN, KANG_MAX=KANG_MAX)

     WRITE(NULERR,*) 'SMOS_SEKF: ILEN, NSTART, NSTOP=',ILEN, NSTART, NSTOP


   IF (ILEN>0) THEN


    ! Loop over active observations  
    LOOP_ACTIVE: DO JOBS=1,ILEN
 
      !Initialize local variables
      ISMOSPOL=NMDI
      ZSMOSANG=RMDI
      ZOBSBC=RMDI

          ! Identify at which grid-point and chunk my observation belong
          IROF = ROBODY(JOBS,MDB_GP_NUMBER)
          JBLOCK = (IROF-1)/NPROMA + 1
          JL = IROF-(JBLOCK-1)*NPROMA
          ! Fill array keeping information of nbr obs per gp and block
          IF (NOBS_SMOS(JL,JBLOCK)<NSMOS_MAX) NOBS_SMOS(JL,JBLOCK)=NOBS_SMOS(JL,JBLOCK)+1

          IMSTP=ROBODY(JOBS,MDB_MODSTEP_AT_TIMESLOT_INDEX)

          !WRITE(NULERR,*) 'SMOS_SEKF: JOBS,IROF,NPROMA,JBLOCK,JL,NOBS_SMOS,YLSMOSOBS=',&
          ! & JOBS,IROF,NPROMA,JBLOCK,JL,NOBS_SMOS(JL,JBLOCK),YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))
          !WRITE(NULERR,*) 'SMOS_SEKF: NINDAT,TSTEP,IHHMNSS,IDIFF,JTST=', NINDAT,TSTEP,IHHMNSS,IDIFF,JTST


         ! Correct observations from bias based on CDF matching
 
         !*  1 initialise one-by-one grid point in an ODB field
         ROBODY(JOBS,MDBTORB)=RMDI

         !*  2.   TRANSFORM BRIGHTNESS TEMPERATURES
         !*  2.1 get nearest neighbour transformation parameters
         ZOBS_LAT   = ROBODY(JOBS,MDBLAT) * RDEGREES
         ZOBS_LON   = ROBODY(JOBS,MDBLON) * RDEGREES
         IF (ZOBS_LON<0.) ZOBS_LON=ZOBS_LON+360.

         II=NINT((ZOBS_LAT-ZLAT0)/ZLATI0+1._JPRB)
         JJ=NINT((ZOBS_LON*RADIANS*FLOAT(ILONE(II)))/(RPI*2._JPRB)+1._JPRB)
         IND=SUM(ILONE(1:II-1))+JJ

         !*  2.2 do transformation and write back to odb
         !*     - check parameters are not missing for respective location

         DO IPOL=0,NPOL_MAX-1
          DO IANG=1,NANG_MAX
            ISMOSPOL=ROBODY(JOBS,MDB_POLARISATION_AT_SMOS)
            ZSMOSANG=ROBODY(JOBS,MDB_TB_ANG_SMOS)
            IF (ISMOSPOL==IPOL .AND. ((ZSMOSANG >= NSMOS_ANG(IANG)-DELTA_ANG) .AND. &
                                     & ZSMOSANG <= NSMOS_ANG(IANG)+DELTA_ANG)) THEN
               !
               IF ((ASMOS(IND,IPOL,IANG) /= RMDI).AND.(BSMOS(IND,IPOL,IANG) /= RMDI) .AND. &
                                                 & (BSMOS(IND,IPOL,IANG) /= 0)) THEN
                  ZOBSBC=BSMOS(IND,IPOL,IANG)*ROBODY(JOBS,MDBVAR)+ASMOS(IND,IPOL,IANG)
                  ROBODY(JOBS,MDBTORB)=-ROBODY(JOBS,MDBVAR)+ZOBSBC
                  WRITE(NULOUT,*) 'obsvalue,a,b,bias,mdbtorb=',ROBODY(JOBS,MDBVAR),ASMOS(IND,IPOL,IANG),& 
                  & BSMOS(IND,IPOL,IANG), -ROBODY(JOBS,MDBVAR)+ZOBSBC,ROBODY(JOBS,MDBTORB),MDBTORB
               ENDIF
               !
           ENDIF
          ENDDO
         ENDDO 

          ! Set a maximum for the number of observations I want to assimilate & fill arrays used in SEKF
          IF (NOBS_SMOS(JL,JBLOCK)<=NSMOS_MAX) THEN
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ZOBS =ROBODY(JOBS,MDBVAR)
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ZOBSBC=ZOBSBC
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ISTEP=IMSTP
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ZANG= ROBODY(JOBS,MDB_TB_ANG_SMOS)
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%IPOL= ROBODY(JOBS,MDB_POLARISATION_AT_SMOS)
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ZOERR= ROBODY(JOBS,MDB_RAD_ACC_PURE_SMOS)
          ENDIF


    ENDDO LOOP_ACTIVE
  
  ENDIF

  ! Deallocate CDF matching parameters
  DEALLOCATE(ASMOS)
  DEALLOCATE(BSMOS)
 
  !Close database
  CALL PUTDB('SMOS_SEKF', 1, IRET, INFO, 0, ZINFO, 0)


CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SEKF_PREP_SMOS',1,ZHOOK_HANDLE)
#include "openmp_obs_undef.h"

END SUBROUTINE SEKF_PREP_SMOS
