SUBROUTINE SPECIMZERO(YDGEOMETRY, YDSPEC)

!**** *SPECIMZERO*  - 

!     PURPOSE.
!     --------
!     Set/check imaginary coef M=0 to 0 in SPA3 and SPA2.
!     (note that there is also a routine named SPEC_IMZERO which does the
!     same thing on some other classes of arrays).

!**   INTERFACE.
!     ----------
!       *CALL* *SPECIMZERO*

!        EXPLICIT ARGUMENTS
!        --------------------
!         none

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     AUTHOR.
!     -------
!        ???

!     MODIFICATIONS.
!     --------------
!     Original : ?
!     C.Soci   07-Oct-2004 set Im coef for n=0 to 0 added (LAM case)
!     K. Yessad (Dec 2008): add comments + cleanings
!     O. Marsden Aug 2016 : replaced use of SPA3 by explicit argument  
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : MYSETW
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
INTEGER(KIND=JPIM) :: JN, IM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPECIMZERO',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, &
 & YDELAP=>YDGEOMETRY%YRELAP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, &
 & MYMS=>YDLAP%MYMS, NSPZERO=>YDLAP%NSPZERO, &
 & NPROCM=>YDMP%NPROCM, NPSP=>YDMP%NPSP)
!-----------------------------------------------------------------------------

IF (MYSETW == NPROCM(0)) THEN
  IF (LELAM) THEN
    IF (NPSP==1) THEN
      DO JN=1,2*(NSMAX+1)
        YDSPEC%SP2D(YDELAP%NESPZERO(JN),:)=0.0_JPRB
      ENDDO 
    ENDIF
    DO JN=1,2*(NSMAX+1)
      YDSPEC%SP3D(:,YDELAP%NESPZERO(JN),:)=0.0_JPRB
    ENDDO 
  ELSE
    IF (NPSP==1) THEN
      DO JN=0,NSMAX
        YDSPEC%SP2D(NSPZERO(JN),:)=0.0_JPRB
      ENDDO
    ENDIF
    DO JN=0,NSMAX
      YDSPEC%SP3D(:,NSPZERO(JN),:)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

! Set imaginary coef for n=0 to zero.
IF (LELAM) THEN
  IF (NPSP==1) THEN
    DO JN=1,NUMP
      IM=MYMS(JN)
      YDSPEC%SP2D(YDELAP%NESM0(IM)+1,:)=0.0_JPRB
      YDSPEC%SP2D(YDELAP%NESM0(IM)+3,:)=0.0_JPRB
    ENDDO
  ENDIF
  DO JN=1,NUMP
    IM=MYMS(JN)
    YDSPEC%SP3D(:,YDELAP%NESM0(IM)+1,:)=0.0_JPRB
    YDSPEC%SP3D(:,YDELAP%NESM0(IM)+3,:)=0.0_JPRB
  ENDDO
ENDIF

!-----------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPECIMZERO',1,ZHOOK_HANDLE)
END SUBROUTINE SPECIMZERO
