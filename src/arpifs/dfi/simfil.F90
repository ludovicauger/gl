SUBROUTINE SIMFIL(KSTEP,LDWIND,PHW)

#ifdef DOC

!**** *SIMFIL* -  Computing simple non-recursive DFI weights

!     Purpose :  Computes filtering weights used during
!     -------    digital filter initialization : ideal low-pass filters

!** Interface :
!   ----------
!              *CALL* *SIMFIL(KSTEP,LDWIND,PHW)*

!              Explicit arguments : KSTEP: number of time-steps in one directono
!              -------------------  LDWIND: using Lanczos window
!                                   PHW: weights

!              Implicit arguments :  None
!              -------------------

!     Method : the cut-off period is equal to the length of integration
!     ------      ( 2*KSTEP*time-step)

!     Externals : None.
!     ---------

!     Reference :     Documentation of ARPEGE/ALADIN
!     ---------

!     Author :        D. Giard    *CNRM/GMAP*
!     ------

!     Modifications :
!     -------------
!        Original : 93-08-26 , from SUEFW
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN)    :: LDWIND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHW(181) 
INTEGER(KIND=JPIM) :: I, J

REAL(KIND=JPRB) :: ZH, ZH0, ZH1, ZH2, ZHSUM, ZKSTEP, ZPI, ZSTEP, ZTETAC, ZWI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Everything reset.
IF (LHOOK) CALL DR_HOOK('SIMFIL',0,ZHOOK_HANDLE)
DO J=1,181
  PHW(J)= 0.0_JPRB
ENDDO
ZPI=2.0_JPRB*ASIN(1.0_JPRB)
ZHSUM = 0.0_JPRB
I=0
ZKSTEP= REAL(KSTEP,JPRB)
ZTETAC= ZPI/ZKSTEP
! Main loop : J=time-step, I=index in PHW, I=KSTEP+1+J
DO J=-KSTEP,KSTEP
  I= I+1
  ZSTEP= REAL(J,JPRB)
  IF (J == 0) THEN
    ZH= ZTETAC/ZPI
  ELSE
! Lanczos window
    IF (LDWIND) THEN
      ZH1= ZSTEP*ZPI/(ZKSTEP+1.0_JPRB)
      ZWI= SIN(ZH1)/ZH1
    ELSE
      ZWI= 1.0_JPRB
    ENDIF
! Weight
    ZH1= ZSTEP*ZPI
    ZH2= SIN(ZSTEP*ZTETAC)
    ZH0= ZH2/ZH1
    ZH= ZWI*ZH0
  ENDIF
  ZHSUM= ZHSUM+ZH
  PHW(I)= ZH
ENDDO
! Normalization : sum of weights= 1
DO J=1,2*KSTEP+1
  PHW(J)= PHW(J)/ZHSUM
ENDDO

IF (LHOOK) CALL DR_HOOK('SIMFIL',1,ZHOOK_HANDLE)
END SUBROUTINE SIMFIL

