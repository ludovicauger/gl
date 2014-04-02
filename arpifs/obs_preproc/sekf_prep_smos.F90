SUBROUTINE SEKF_PREP_SMOS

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
!
!     ------------------------------------------------------------------

USE PARKIND1 ,ONLY : JPIM ,JPRB
USE YOMHOOK  ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   ,ONLY : YRDIM
!USE YOMDYN   ,ONLY : TSTEP
USE YOMLUN   ,ONLY : NULOUT, NULERR
USE YOMDB
USE YOMANCS  ,ONLY : RMDI, NMDI, RADIANS, RDEGREES
USE YOMCST   ,ONLY : RPI
USE YOMSMOS  ,ONLY : NSMOS_MAX, ASMOS, BSMOS, ILONE, ZLAT0, ZLATI0
USE YOMSEKF  ,ONLY : NOBS_SMOS, YLSMOSOBS

!USE ODBUTIl , ONLY : ODB_tdiff

IMPLICIT NONE

INTEGER(KIND=JPIM)              :: JBLOCK, JL, JOBS, IROF
INTEGER(KIND=JPIM)              :: II, JJ, IND
INTEGER(KIND=JPIM)              :: INFO(0), ILEN
INTEGER(KIND=JPIM)              :: IRET
INTEGER(KIND=JPIM)              :: IMSTP
REAL(KIND=JPRB)                 :: ZOBS_LAT, ZOBS_LON

REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
REAL(KIND=JPRB)                 :: ZINFO(1)
REAL(KIND=JPRB),ALLOCATABLE     :: ZOBSBC(:)

#include "getdb.h"
#include "putdb.h"

#include "openmp_obs.h"


!     ------------------------------------------------------------------

ASSOCIATE(NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS)
IF (LHOOK) CALL DR_HOOK('SEKF_PREP_SMOS',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) 'START SEKF_PREP_SMOS'


!*     0.0 Set up
!*

! Allocate and initialize arrays
  ALLOCATE(NOBS_SMOS(NPROMA,NGPBLKS))
  ALLOCATE(YLSMOSOBS(NPROMA,NGPBLKS,NSMOS_MAX))

  NOBS_SMOS(:,:) = 0_JPIM
  YLSMOSOBS(:,:,:)%ZOBS=RMDI
  YLSMOSOBS(:,:,:)%ISTEP=NMDI
  YLSMOSOBS(:,:,:)%IPOL=NMDI
  YLSMOSOBS(:,:,:)%ZANG=RMDI


  WRITE(NULOUT,*) 'sekf_prep_smos: size nobs_smos= ',size(NOBS_SMOS),nproma,ngpblks

     CALL GETDB('SMOS_SEKF',1, ILEN, INFO, 0, ZINFO, 0, &
               & -1, -1, -1, -1, -1, -1)

     WRITE(NULERR,*) 'SMOS_SEKF: ILEN for active obs=',ILEN


   IF (ILEN>0) THEN

    ALLOCATE(ZOBSBC(ILEN))
    ZOBSBC(:)=RMDI

    ! Loop over active observations  
    LOOP_ACTIVE: DO JOBS=1,ILEN

          ! Identify at which grid-point and chunk my observation belong
          IROF = ROBODY(JOBS,MDB_GP_NUMBER)
          JBLOCK = (IROF-1)/NPROMA + 1
          JL = IROF-(JBLOCK-1)*NPROMA
          ! Fill array keeping information of nbr obs per gp and block
          IF (NOBS_SMOS(JL,JBLOCK)<NSMOS_MAX) NOBS_SMOS(JL,JBLOCK)=NOBS_SMOS(JL,JBLOCK)+1

          IMSTP=ROBODY(JOBS,MDB_MODSTEP_AT_TIMESLOT_INDEX)
 
          ! Set a maximum for the number of observations I want to assimilate
          IF (NOBS_SMOS(JL,JBLOCK)<=NSMOS_MAX) THEN
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ZOBS =ROBODY(JOBS,MDBVAR)
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ISTEP=IMSTP
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%ZANG= ROBODY(JOBS,MDB_TB_ANG_SMOS) 
             YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))%IPOL= ROBODY(JOBS,MDB_POLARISATION_AT_SMOS)
          ENDIF

         !WRITE(NULERR,*) 'SMOS_SEKF: JOBS,IROF,NPROMA,JBLOCK,JL,NOBS_SMOS,YLSMOSOBS=', JOBS,IROF,NPROMA,&
         !                 & JBLOCK,JL,NOBS_SMOS(JL,JBLOCK),YLSMOSOBS(JL,JBLOCK,NOBS_SMOS(JL,JBLOCK))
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
         IF ((ASMOS(IND) /= RMDI).AND.(BSMOS(IND) /= RMDI).AND.(BSMOS(IND) /= 0)) THEN
            ZOBSBC(JOBS)=ASMOS(IND)*ROBODY(JOBS,MDBVAR)+BSMOS(IND)
            ROBODY(JOBS,MDBTORB)=-ROBODY(JOBS,MDBVAR)+ZOBSBC(JOBS)
            !WRITE(NULOUT,*) 'obsvalue,a,b,bias,mdbtorb=',ROBODY(JOBS,MDBVAR),ASMOS(IND),& 
            !& BSMOS(IND), -ROBODY(JOBS,MDBVAR)+ZOBSBC(JOBS),ROBODY(JOBS,MDBTORB),MDBTORB
         ENDIF

    ENDDO LOOP_ACTIVE
  
  ENDIF

  !Close database
  CALL PUTDB('SMOS_SEKF', 1, IRET, INFO, 0, ZINFO, 0)

CALL FLUSH(NULOUT)

IF (LHOOK) CALL DR_HOOK('SEKF_PREP_SMOS',1,ZHOOK_HANDLE)

END ASSOCIATE
#include "openmp_obs_undef.h"

END SUBROUTINE SEKF_PREP_SMOS
