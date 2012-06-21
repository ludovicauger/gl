SUBROUTINE EOF_MATRIX(PVAZIN,PVAZOUT)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LOBS     ,&
            &LOBSC1   ,LOBSREF  ,LSIMOB  ,NCNTVAR
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : SCALP_DV ,RSCALP_DV, SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMVAR   , ONLY : NSIM4D
USE YOMLCZ   , ONLY : NLANCOUNT,NLANTYPE ,NWTRMIN0 ,NWTRMAX0 ,&
            &NWTRMIN1 ,NWTRMAX1 ,LANCZOS  ,LOCNORM  ,TSTEP_STATE_4D
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
USE YOMCT3   , ONLY : NSTEP
USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
USE YOMSKF   , ONLY : LSKF
USE YOMSP    , ONLY : SPQ,SPSP,SPA3,SPA2
USE YOMDIM   , ONLY : NS3D, NS2D
USE CONTROL_VECTORS

#ifdef DOC

!**** *EOF_MATRIX* - Computes resultant control vector for linear operator

!     Purpose.
!     --------
!           For input vector gives the result of applying the adjoint model
!           followed by the tangent linear model, integrated over time.

!**   Interface.
!     ----------
!        *CALL* *EOF_MATRIX(PVAZIN,PVAZOUT)

!        Explicit arguments :
!        --------------------
!        PVAZIN : input variable  (DO NOT MODIFY in the sub)
!        PVAZOUT: output variable

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        CAININ, CMACTL, CAINAD, CMACAD, CAIN, CNT3TL, CNT3AD,

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher    *ECMWF*  (based on EOF_MATRIX)

!     Modifications.
!     --------------
!        Original : 2003-03-21
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

TYPE(control_vector) :: PVAZIN, PVAZOUT
TYPE(control_vector) :: ZWEIGHTS, ZZERO
TYPE(control_vector) :: ZVAZX, ZVAZG, ZVAZY, ZVAZH

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILANTYPE, ITYPE, JN, idum

LOGICAL :: LLSKF

!     LOCAL REAL SCALARS

!     ------------------------------------------------------------------

!*    1. Define the EOF_MATRIX operator for the Lanczos algorithm
!     -----------------------------------------------------------

idum=-999

!     Update Lanczos counter

NLANCOUNT=NLANCOUNT+1
WRITE(NULOUT,'('' >> Sub EOF_MATRIX << '')')
WRITE(NULOUT,'('' - Lan counter= '',I5,'' - Int type= '',&
      &I2)') NLANCOUNT,NLANTYPE

CALL ALLOCATE_CTLVEC(ZVAZX)
CALL ALLOCATE_CTLVEC(ZVAZG)

!     ------------------------------------------------------------------
IF (NLANTYPE==1) THEN
!     ------------------------------------------------------------------

!     NLANTYPE=1: linear and adjoint integration with
!                 - local projection operator
!                 - initial spectral truncation
!                 - final spectral truncation

!     - norm control

  ZVAZX%data =PVAZIN%data  * RSCALPSQRT_DV%data 

!     - adj inverse canonical inject

  CALL CAININAD (ZVAZX)

!--- Call CNT3TL and throw away the results!
!--- (It should not be necessary to call CNT3TL here. Unfortunately, 
!--- the job fails without it. Presumably, something gets allocated
!--- during CNT3TL and the deallocated during CNT3AD.)

  N1HIS=0
  CALL CNT3TL
  N1HIS=1
  CALL CAININAD (ZVAZX)

!     - adjoint integration (adjoint if calculationg EOFs)

  N1HIS=0
  CALL CNT3AD
  N1HIS=1

!     - call operator to localize the output field into a defined area
!       in gg space

  IF(LOCNORM) CALL LCNORAD

  ZVAZG%data(:) = 0.0_JPRB
  CALL CAINAD (ZVAZG)

!     - Trapezoidal rule integration gives weight 0.5 to end points

  ZVAZG%data(:) = 0.5*ZVAZG%data(:)

!     - adj of inverse of canonical injection

  CALL CAIN (ZVAZG)

!     - adj of localization operator

  IF(LOCNORM) CALL LCNORTL

!     - adj of adj integration (linear integration if calculating EOFs)

  N1HIS=0
  CALL CNT3TL
  N1HIS=1

!     - inverse canonical inject

  CALL CAININ (ZVAZG)

!     - from IFS-variables to pseudo-variables

  PVAZOUT%data = ZVAZG%data * SCALPSQRT_DV%data

!     - Trapezoidal rule integration. Add end point and multiply by dt

  ZVAZX%data =PVAZIN%data  * RSCALPSQRT_DV%data 
  CALL CAININAD (ZVAZX)
  IF(LOCNORM) CALL LCNORAD
  ZVAZG%data(:) = 0.0_JPRB
  CALL CAINAD (ZVAZG)
  CALL CAIN (ZVAZG)
  IF(LOCNORM) CALL LCNORTL
  CALL CAININ (ZVAZG)

  PVAZOUT%data = TSTEP_STATE_4D*(PVAZOUT%data + 0.5*ZVAZG%data)

!     ------------------------------------------------------------------
ELSE
  CALL ABOR1 ('EOF_MATRIX CALLED FOR NLANTYPE/=1')
ENDIF

CALL DEALLOCATE_CTLVEC(ZVAZX)
CALL DEALLOCATE_CTLVEC(ZVAZG)

!     ------------------------------------------------------------------
NSIM4D=NSIM4D+1
!     -------------------------------------------------------------------
RETURN
END SUBROUTINE EOF_MATRIX
!     -------------------------------------------------------------------

