#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!OPTION! -O nochg
!OCL  NOUNROLL,NOPREEX,NOEVAL
SUBROUTINE SUHDVPN(PREXPDH,PSLEVDH1,PSLEVDH2,KNSHD)

!**** *SUHDVPN*   - Initialize vertical profiles N(l) for horizontal diffusion (3D models).

!     Purpose.
!     --------

!      Compute N(l) between NSMAX and NSREFDH.

!**   Interface.
!     ----------
!        *CALL* *SUHDVPN

!     Explicit arguments :
!     --------------------

!      INPUT:
!       PREXPDH    : order of the diffusion.
!       PSLEVDH1   : first threshold for the pressure dependency scaled by VP00.
!       PSLEVDH2   : second threshold for the pressure dependency scaled by VP00 (PSLEVDH2<=PSLEVDH1).

!      OUTPUT:
!       KNSHD     : vertical profile N(l).

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!      K. YESSAD (CNRM/GMAP) after SUHDF.
!      Original : Jan 2012

!     Modifications.
!     --------------
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMVERT  , ONLY : YRVAB
USE YOMLUN   , ONLY : NULOUT
USE YOMDYN   , ONLY : YRDYN
USE YOMSTA   , ONLY : YRSTA

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN)     :: PREXPDH
REAL(KIND=JPRB),INTENT(IN)     :: PSLEVDH1
REAL(KIND=JPRB),INTENT(IN)     :: PSLEVDH2
INTEGER(KIND=JPIM),INTENT(OUT) :: KNSHD(YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEVG
INTEGER(KIND=JPIM) :: INSHDI(YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZEPS, ZP1DH, ZP2DH
REAL(KIND=JPRB) :: ZNSMAX,ZNSREFDH,ZNSREFDHR,ZNSMAXR,ZNSR

LOGICAL :: LLVCST ! if T, final profile for KNSHD is vertically constant.

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NSMAX=>YRDIM%NSMAX, &
 & NSREFDH=>YRDYN%NSREFDH)
IF (LHOOK) CALL DR_HOOK('SUHDVPN',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    VERTICAL PROFILES.
!              ------------------

ZEPS=1.E-6_JPRB

ZNSREFDH=REAL(NSREFDH,JPRB)
ZNSMAX=REAL(NSMAX,JPRB)
ZNSREFDHR=ZNSREFDH**PREXPDH
ZNSMAXR=ZNSMAX**PREXPDH

IF (PSLEVDH2 < PSLEVDH1 .AND. NSREFDH < NSMAX) THEN
  ZP1DH=MAX(2.0_JPRB*ZEPS,PSLEVDH1*YRVAB%VP00)
  ZP2DH=MIN(MAX(ZEPS,PSLEVDH2*YRVAB%VP00),ZP1DH-ZEPS)
  DO JLEVG=1,NFLEVG
    IF(YRSTA%STPRE(JLEVG) >= ZP1DH) THEN
      INSHDI(JLEVG)=NSMAX
    ELSEIF(YRSTA%STPRE(JLEVG) >= ZP2DH) THEN
      ZNSR=((ZP1DH*(YRSTA%STPRE(JLEVG)-ZP2DH))/(YRSTA%STPRE(JLEVG)*(ZP1DH-ZP2DH)))*ZNSMAXR &
       & +((ZP2DH*(YRSTA%STPRE(JLEVG)-ZP1DH))/(YRSTA%STPRE(JLEVG)*(ZP2DH-ZP1DH)))*ZNSREFDHR
      INSHDI(JLEVG)=NINT(ZNSR**(1._JPRB/PREXPDH))
    ELSE
      INSHDI(JLEVG)=NSREFDH
    ENDIF
  ENDDO
  LLVCST=.FALSE.
ELSE
  INSHDI(1:NFLEVG)=NSMAX
  LLVCST=.TRUE.
ENDIF

KNSHD(:)=INSHDI(:)

!     ------------------------------------------------------------------

!*       2.    PRINTINGS.
!              ----------

IF (LLVCST) THEN
  WRITE(NULOUT,'(A)') ' KNSHD=NSMAX at all levels '
ELSE
  WRITE(NULOUT,'(A)') ' * KNSHD:'
  WRITE(NULOUT,'(25(1X,I4))') (KNSHD(JLEVG),JLEVG=1,NFLEVG)
ENDIF
WRITE(NULOUT,'(A)')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDVPN',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUHDVPN
