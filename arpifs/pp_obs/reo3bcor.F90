SUBROUTINE REO3BCOR(KOBS,KSAT,KSENS,ZSOE)

!**** *REO3BCOR - Calculates bias correction for ozone data

!     PURPOSE
!     -------
!     Routine called by hrert.F90 to estimate bias for reo3 ozone layers
!     and load bias into odb for later use by analysis.

!     INPUT
!     -----
!     kobs      - report pointer
!     ksat      - satellite id                            
!     ksens     - observation sensor id                            
!     zsoe      - solar elevation (used as predictor)

!     OUTPUT
!     ------
!     NONE

!     EXTERNALS
!     ---------
!     NONE

!     AUTHOR
!     ------
!     Antje Dethof 28/04/2003
!
!     MODIFICATIONS
!     -------------
!---------------------------------------------------------

#include "tsmbkind.h"

USE YOMDB
USE yom_reo3_bcor, ONLY : o3bc_info,nbc_info
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI
USE YOMVNMB  , ONLY : NVNUMB

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: kobs,ksat,ksens
REAL_B,INTENT(IN)      :: zsoe

! Local variables
INTEGER :: jc,jcor,jpred,jbody
REAL    :: zbias
REAL, ALLOCATABLE, DIMENSION(:)    :: zpreds    ! Predictors needed
LOGICAL, ALLOCATABLE, DIMENSION(:) :: llgood_preds

#include "fcobs.h"

#include "openmp_obs.h"

!====================================================

!*    1    Preparations
!         ------------

IF(nbc_info <= 0) RETURN

jcor=0
DO jc=1,nbc_info
  IF(o3bc_info(jc)%sat_id == ksat   &
   & .AND. o3bc_info(jc)%sensor == ksens) jcor = jc
ENDDO

!IF (jcor <= 0) THEN
!  WRITE(nulout,*) 'INFO REO3BCOR: No bias correction information available!'
!  WRITE(nulout,*) '  Satid,sensor:',ksat,ksens
!  WRITE(nulout,*) '  No bias correction calculated.'
! RETURN
!ENDIF

!     2   Compute bias from model input
!         -----------------------------
!     

IF(o3bc_info(jcor)%npreds > 0)THEN

  ALLOCATE(zpreds(o3bc_info(jcor)%npreds))
  ALLOCATE(llgood_preds(o3bc_info(jcor)%npreds))
  llgood_preds=.false.

  DO jpred = 1, o3bc_info(jcor)%npreds
    SELECT CASE (TRIM(o3bc_info(jcor)%pred_name(jpred)))
      CASE ('soe')
        IF( ZSOE /= rmdi )THEN
          zpreds(jpred) = zsoe
        ELSE
          WRITE(nulout,*) 'WARNING REO3BCOR: soe not avail.'
          WRITE(nulout,*) '  satid,sensor',o3bc_info(jcor)%sat_id,&
           &                  o3bc_info(jcor)%sensor
          WRITE(nulout,*) '  No bias correction calculated.'
          DEALLOCATE(zpreds)
        RETURN
        ENDIF
      CASE DEFAULT
        WRITE(nulout,*) 'WARNING REO3BCOR: Unimplemented predictor name: '//&
         &                 TRIM(o3bc_info(jcor)%pred_name(jpred))
        WRITE(nulout,*) '  No bias correction calculated.'
        DEALLOCATE(zpreds)
        RETURN
    END SELECT
  END DO

!     3   Apply correction
!         ----------------

  zbias=_ZERO_
  WHERE(zpreds >= o3bc_info(jcor)%pred_min .AND. &
    &   zpreds <= o3bc_info(jcor)%pred_max)
    llgood_preds = .true.
  ELSEWHERE
    llgood_preds = .false.
  END WHERE

  IF (ANY(llgood_preds)) THEN
    zbias = o3bc_info(jcor)%coef(0)     &
       & + SUM(zpreds*o3bc_info(jcor)%coef(1:o3bc_info(jcor)%npreds), &
       &       MASK = llgood_preds)
  ELSE
    WRITE(nulout,*) 'INFO REO3BCOR: Outside valid range of predictors.'
    WRITE(nulout,*) '  No bias correction calculated.'
  ENDIF

!     4   Load biases into ODB
!         --------------------

  DO JBODY= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1      ! loop body entries 
    IF(MOBODY(JBODY,MDBVNM) == NVNUMB(68)) THEN  ! Found reo3 datum
      IF(ROBODY(JBODY,MDBVAR) /= RMDI) THEN 
        ROBODY(JBODY,MDBTORB)= ROBODY(JBODY,MDBVAR)*zbias !Bias estimate
      ELSE
        ROBODY(JBODY,MDBTORB)=RMDI
      ENDIF
    ENDIF
  ENDDO

!*    5   Tidy up
!         -------

  DEALLOCATE(zpreds)
  DEALLOCATE(llgood_preds)
!ELSE
!  WRITE(nulout,*) 'REO3BCOR: No bias correction applied'
!  WRITE(nulout,*) '  satid,sensor',o3bc_info(jcor)%sat_id,&
!    &                o3bc_info(jcor)%sensor
ENDIF

RETURN
END SUBROUTINE REO3BCOR
