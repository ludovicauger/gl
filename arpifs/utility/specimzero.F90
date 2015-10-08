SUBROUTINE SPECIMZERO(YDGEOMETRY)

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
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : MYSETW
USE YOMSP    , ONLY : SPA3
USE YOMCT0   , ONLY : LELAM
USE YOMLAP   , ONLY : YRLAP
USE YEMLAP   , ONLY : YRLEP
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JN, IM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPECIMZERO',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, &
 & MYMS=>YRLAP%MYMS, NSPZERO=>YRLAP%NSPZERO, &
 & NPROCM=>YDMP%NPROCM, NPSP=>YDMP%NPSP)
!-----------------------------------------------------------------------------

IF (MYSETW == NPROCM(0)) THEN
  IF (LELAM) THEN
    IF (NPSP==1) THEN
      DO JN=1,2*(NSMAX+1)
        SPA3%SP2D(YRLEP%NESPZERO(JN),:)=0.0_JPRB
      ENDDO 
    ENDIF
    DO JN=1,2*(NSMAX+1)
      SPA3%SP3D(:,YRLEP%NESPZERO(JN),:)=0.0_JPRB
    ENDDO 
  ELSE
    IF (NPSP==1) THEN
      DO JN=0,NSMAX
        SPA3%SP2D(NSPZERO(JN),:)=0.0_JPRB
      ENDDO
    ENDIF
    DO JN=0,NSMAX
      SPA3%SP3D(:,NSPZERO(JN),:)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

! Set imaginary coef for n=0 to zero.
IF (LELAM) THEN
  IF (NPSP==1) THEN
    DO JN=1,NUMP
      IM=MYMS(JN)
      SPA3%SP2D(YRLEP%NESM0(IM)+1,:)=0.0_JPRB
      SPA3%SP2D(YRLEP%NESM0(IM)+3,:)=0.0_JPRB
    ENDDO
  ENDIF
  DO JN=1,NUMP
    IM=MYMS(JN)
    SPA3%SP3D(:,YRLEP%NESM0(IM)+1,:)=0.0_JPRB
    SPA3%SP3D(:,YRLEP%NESM0(IM)+3,:)=0.0_JPRB
  ENDDO
ENDIF

!-----------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPECIMZERO',1,ZHOOK_HANDLE)
END SUBROUTINE SPECIMZERO
