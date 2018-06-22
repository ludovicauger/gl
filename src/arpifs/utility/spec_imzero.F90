SUBROUTINE SPEC_IMZERO(YDGEOMETRY,YDSP)

!   Purpose.
!   --------
!     Set/check imaginary coef M=0 to 0.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   08-Jul-2005
!     L. Auger   08-Jul-2005 add ALADIN case
!     R. El Khatib: 31-Aug-2007 Protection against aggressive optimisation on NEC
!     B. Chapnik 29-aug-2007 bugfix
! ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMCT0  , ONLY: LELAM
USE YOMMP0, ONLY : MYSETW
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(IN)          :: YDGEOMETRY
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP

INTEGER(KIND=JPIM) :: JF, JN, JL, II, JM, IM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC_IMZERO',0,ZHOOK_HANDLE)
ASSOCIATE(NPROCM=>YDGEOMETRY%YRMP%NPROCM,YRLAP=>YDGEOMETRY%YRLAP)

IF (LELAM) THEN
!!!!!!For LAM each harmonics (M,N) is represented by group of 4 elements
!!!!!For wave M=0, #3 and #4 are zeros for each of (NSMAX +1)  N-waves
!!!!!The address of the JNth (0:NSMAX) N-wave element is JN*4+1,...,JN*4+4  
 IF (MYSETW==NPROCM(0)) THEN

    DO JN=0,YDSP%NSMAX
     II=4*JN ! II=4*(JN+1-1)
     IF (YDSP%NS2D>0) THEN 
      DO JF = 1,YDSP%NS2D
       YDSP%SP2D(II+3,JF)=0.0_JPRB
       YDSP%SP2D(II+4,JF)=0.0_JPRB
      ENDDO
     ENDIF
     IF (YDSP%NS3D>0) THEN 
      DO JF = 1, YDSP%NS3D
       DO JL= 1, YDSP%NFLEVL
        YDSP%SP3D(JL,II+3,JF)=0.0_JPRB
        YDSP%SP3D(JL,II+4,JF)=0.0_JPRB
        
       ENDDO
      ENDDO
     ENDIF
    ENDDO
   
  ENDIF

!!!! Due to elliptic truncation for each M-wave 
!!!! there is a different number of N-waves;
!!!! NESM0(IM) is the address of the first element of the 
!!!! N=0 group  for M=IM wave; #2 and #4 of this group should be zero
!!!! Each processor treats NUMP waves
!!!! The indexes of all M-waves treated by each processor is stored in YRLAP
  DO JM=1,YDSP%NUMP
    IM=YRLAP%MYMS(JM)
    II=YDSP%NESM0(IM)
    IF (YDSP%NS2D>0) THEN
    DO JF=1,YDSP%NS2D
     YDSP%SP2D(II+1,JF)=0.0_JPRB
     YDSP%SP2D(II+3,JF)=0.0_JPRB
    ENDDO 
    ENDIF
    IF (YDSP%NS3D>0) THEN
    DO JF=1,YDSP%NS3D
     DO JL=1,YDSP%NFLEVL
      YDSP%SP3D(JL,II+1,JF)=0.0_JPRB
      YDSP%SP3D(JL,II+3,JF)=0.0_JPRB 
     ENDDO
    ENDDO
   ENDIF
  ENDDO

!!!The mean value: #1 element of group for (M=0,N=0) for
!!!DIV and VOR should be zero 
  IF (YDSP%NESM0(0) > 0) THEN
!   Set div, vor mean value to zero.
    IF (ASSOCIATED(YDSP%DIV)) YDSP%DIV(:,YDSP%NESM0(0))=0.0_JPRB
    IF (ASSOCIATED(YDSP%VOR)) YDSP%VOR(:,YDSP%NESM0(0))=0.0_JPRB
  ENDIF
ELSE
  IF (YDSP%NASM0(0) > 0) THEN
    DO JN=0,YDSP%NSMAX
      II=YDSP%NASM0(0)+1+2*JN
      DO JF=1,YDSP%NS2D
        YDSP%SP2D(II,JF)=0.0_JPRB
      ENDDO
      DO JF=1,YDSP%NS3D
        DO JL=1,YDSP%NFLEVL
          YDSP%SP3D(JL,II,JF)=0.0_JPRB
        ENDDO
      ENDDO
    ENDDO
!   Set div, vor mean value to zero.
    IF (ASSOCIATED(YDSP%DIV)) YDSP%DIV(:,YDSP%NASM0(0))=0.0_JPRB
    IF (ASSOCIATED(YDSP%VOR)) YDSP%VOR(:,YDSP%NASM0(0))=0.0_JPRB

  ENDIF
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPEC_IMZERO',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC_IMZERO
