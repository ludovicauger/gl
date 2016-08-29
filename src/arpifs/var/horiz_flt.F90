SUBROUTINE HORIZ_FLT(YDGEOMETRY,PTRUNC,PSP,LD_COS_SQUARED)
!-----------------------------------------------------------------------
!*** *HORIZ_FLT* ***
!
!   Purpose:
!   --------
!      Apply a spectral filter with a given truncation
! 
!   Interface:
!   ----------
!      CALL HORIZ_FLT(YDGEOMETRY,PTRUNC,PSP,LD_COS_SQUARED)
! 
!   Explicit arguments: 
!   -------------------- 
!      YDGEOMETRY : geometry type  
!      PTRUNC : filtering truncation
!      PSP : spectral field
!      LD_COS_SQUARED : use of the original cos^2 filtering kernel
!
!   Reference:
!   ----------
!
!   Author:
!   -------
!      Benjamin Ménétrier and Yann Michel
! 
!   Modifications:
!   --------------
!      Original   2015-05-19
!                 2015-07-01 - Y. Michel: use altenative filtering kernel
!-----------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCST,   ONLY : RPI
USE YOMCT0   , ONLY : LELAM
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB),INTENT(IN) :: PTRUNC
REAL(KIND=JPRB),INTENT(INOUT) :: PSP(:,:)
LOGICAL, INTENT(IN) :: LD_COS_SQUARED
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: INM,IM,JN,JM,JMLOC,JIR
REAL(KIND=JPRB) :: ZKSTAR,ZTRUNC,ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZGN(:) 
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HORIZ_FLT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
& YDLAP=>YDGEOMETRY%YRLAP,YDLEP=>YDGEOMETRY%YRELAP,YDEDIM=>YDGEOMETRY%YREDIM)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, NMSMAX=>YDDIM%NMSMAX)
!-----------------------------------------------------------------------
ZTRUNC=MAX(PTRUNC,TINY(0.0_JPRB))
!-----------------------------------------------------------------------
!* Spectral filtering
IF (LELAM) THEN
  DO JMLOC=1,NUMP
    JM=YDLAP%MYMS(JMLOC)
    DO JN=0,YDEDIM%NISNAX(JM)
      INM=YDLEP%NESM0(JM)+JN*4
      ZKSTAR=SQRT((REAL(JM,JPRB)/REAL(NMSMAX,JPRB))**2 + (REAL(JN,JPRB)/REAL(NSMAX,JPRB))**2)*REAL(NSMAX,JPRB)
      PSP(1,INM:INM+3)=PSP(1,INM:INM+3)*EXP(-0.5_JPRB*ZKSTAR**2/ZTRUNC**2)
    ENDDO
  ENDDO
ELSE
  IF (.NOT. LD_COS_SQUARED) THEN
    !* SOAR-kernel from GEN_CORR_PERT
    ALLOCATE(ZGN(0:NSMAX))
    DO JN=0,NSMAX
      ZZ = 1.0_JPRB + REAL(JN*(JN+1),JPRB)/ZTRUNC**2
      ZGN(JN) = 1.0_JPRB/(ZZ*ZZ*SQRT(ZZ))
    ENDDO
  ENDIF
  !* Apply filter
  DO JMLOC=1,NUMP
    IM=YDLAP%MYMS(JMLOC)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM =YDLAP%NASM0(IM)+(JN-IM)*2+JIR
        IF (LD_COS_SQUARED) THEN
          !* Original Mike's cos-squared kernel (has negative lobes)
          !* Place limit on truncation<NSMAXT rather than built in filter
          PSP(1,INM)=PSP(1,INM)* &
                  &  (COS(0.5_JPRB*RPI*MIN(REAL(JN,JPRB),ZTRUNC)/ZTRUNC))**2
        ELSE
          !* SOAR-kernel from GEN_CORR_PERT (positive)
          PSP(1,INM)=PSP(1,INM)*ZGN(JN)
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  IF (.NOT. LD_COS_SQUARED) DEALLOCATE(ZGN)
ENDIF
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HORIZ_FLT',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE HORIZ_FLT
