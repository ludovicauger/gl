#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!OPTION! -O nochg
!OCL  NOUNROLL,NOPREEX,NOEVAL
SUBROUTINE SUEHDVPN(PREXPDH,PSLEVDH1,PSLEVDH2,KNSHD,KNMSHD)

!**** *SUEHDVPN*   - Initialize vertical profiles N(l) for horizontal diffusion (3D models).
!                    LAM models version

!     Purpose.
!     --------

!      Compute N(l) between NSMAX and NSREFDH and Nm(l) between NMSMAX and NSREFDH.
!      In LAM models calculation must take account of the fact
!      that NMSMAX may be different from NSMAX, and we must also
!      consider 1D and 2D models with either NSMAX or NMSMAX <=1.
!      For each calculation we must consider the following cases:
!      * NSMAX=1, NMSMAX=0: 1D model.
!      * NSMAX>1, NMSMAX=0: meridian 2D model.
!      * NSMAX=0, NMSMAX>0: zonal 2D model.
!      * 3D model with NMSMAX>NSMAX.
!      * 3D model with NMSMAX=NSMAX.
!      * 3D model with NMSMAX<NSMAX.

!**   Interface.
!     ----------
!        *CALL* *SUEHDVPN

!     Explicit arguments :
!     --------------------

!      INPUT:
!       PREXPDH    : order of the diffusion.
!       PSLEVDH1   : first threshold for the pressure dependency scaled by VP00.
!       PSLEVDH2   : second threshold for the pressure dependency scaled by VP00 (PSLEVDH2<=PSLEVDH1).

!      OUTPUT:
!       KNSHD     : vertical profile N(l).
!       KNMSHD    : vertical profile Nm(l).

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
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modufied modules
!                              and renamed namelists and functions
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX    ,NMSMAX
USE YOMDIMV  , ONLY : NFLEVG 
USE YOMVERT  , ONLY : YRVAB
USE YOMLUN   , ONLY : NULOUT
USE YOMDYN   , ONLY : NSREFDH
USE YOMSTA   , ONLY : STPRE

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN)     :: PREXPDH
REAL(KIND=JPRB),INTENT(IN)     :: PSLEVDH1
REAL(KIND=JPRB),INTENT(IN)     :: PSLEVDH2
INTEGER(KIND=JPIM),INTENT(OUT) :: KNSHD(NFLEVG)
INTEGER(KIND=JPIM),INTENT(OUT) :: KNMSHD(NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEVG
INTEGER(KIND=JPIM) :: INSHDI(NFLEVG)
INTEGER(KIND=JPIM) :: INMSHDI(NFLEVG)
INTEGER(KIND=JPIM) :: INMSREFDH,INSREFDH

REAL(KIND=JPRB) :: ZEPS, ZP1DH, ZP2DH
REAL(KIND=JPRB) :: ZNSMAX,ZNSREFDH,ZNSREFDHR,ZNSMAXR,ZNSR
REAL(KIND=JPRB) :: ZNMSMAX,ZNMSREFDH,ZNMSREFDHR,ZNMSMAXR,ZNMSR

LOGICAL :: LLVCST ! if T, final profile for KNSHD and KNMSHD is vertically constant.

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEHDVPN',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    VERTICAL PROFILES.
!              ------------------

ZEPS=1.E-6_JPRB

IF (NSMAX<=1 .AND. NMSMAX==0) THEN

  ! * 1D model.
  INSHDI(1:NFLEVG)=NSMAX
  INMSHDI(1:NFLEVG)=NMSMAX
  LLVCST=.TRUE.

ELSEIF (NSMAX>1 .AND. NMSMAX==0) THEN

  ! * Meridian 2D model.

  ZNSREFDHR=(REAL(NSREFDH,JPRB))**PREXPDH
  ZNSMAXR=(REAL(NSMAX,JPRB))**PREXPDH

  IF (PSLEVDH2 < PSLEVDH1 .AND. NSREFDH < NSMAX) THEN
    ZP1DH=MAX(2.0_JPRB*ZEPS,PSLEVDH1*YRVAB%VP00)
    ZP2DH=MIN(MAX(ZEPS,PSLEVDH2*YRVAB%VP00),ZP1DH-ZEPS)
    DO JLEVG=1,NFLEVG
      IF(STPRE(JLEVG) >= ZP1DH) THEN
        INSHDI(JLEVG)=NSMAX
      ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
        ZNSR=((ZP1DH*(STPRE(JLEVG)-ZP2DH))/(STPRE(JLEVG)*(ZP1DH-ZP2DH)))*ZNSMAXR &
         & +((ZP2DH*(STPRE(JLEVG)-ZP1DH))/(STPRE(JLEVG)*(ZP2DH-ZP1DH)))*ZNSREFDHR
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
  INMSHDI(1:NFLEVG)=0

ELSEIF (NSMAX==0 .AND. NMSMAX>0) THEN

  ! * Zonal 2D model.

  ZNMSREFDHR=(REAL(NSREFDH,JPRB))**PREXPDH
  ZNMSMAXR=(REAL(NMSMAX,JPRB))**PREXPDH

  IF (PSLEVDH2 < PSLEVDH1 .AND. NSREFDH < NMSMAX) THEN
    ZP1DH=MAX(2.0_JPRB*ZEPS,PSLEVDH1*YRVAB%VP00)
    ZP2DH=MIN(MAX(ZEPS,PSLEVDH2*YRVAB%VP00),ZP1DH-ZEPS)
    DO JLEVG=1,NFLEVG
      IF(STPRE(JLEVG) >= ZP1DH) THEN
        INMSHDI(JLEVG)=NMSMAX
      ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
        ZNMSR=((ZP1DH*(STPRE(JLEVG)-ZP2DH))/(STPRE(JLEVG)*(ZP1DH-ZP2DH)))*ZNMSMAXR &
         & +((ZP2DH*(STPRE(JLEVG)-ZP1DH))/(STPRE(JLEVG)*(ZP2DH-ZP1DH)))*ZNMSREFDHR
        INMSHDI(JLEVG)=NINT(ZNMSR**(1._JPRB/PREXPDH))
      ELSE
        INMSHDI(JLEVG)=NSREFDH
      ENDIF
    ENDDO
    LLVCST=.FALSE.
  ELSE
    INMSHDI(1:NFLEVG)=NMSMAX
    LLVCST=.TRUE.
  ENDIF
  INSHDI(1:NFLEVG)=0

ELSE

  ! * 3D models.

  IF (NMSMAX>NSMAX) THEN

    INMSREFDH=NSREFDH
    ZNMSREFDH=REAL(NSREFDH,JPRB)
    ZNSMAX=REAL(NSMAX,JPRB)
    ZNMSMAX=REAL(NMSMAX,JPRB)
    ZNSREFDH=ZNMSREFDH*ZNSMAX/ZNMSMAX
    INSREFDH=NINT(ZNSREFDH)
    ZNMSREFDHR=ZNMSREFDH**PREXPDH
    ZNMSMAXR=ZNMSMAX**PREXPDH

    IF (PSLEVDH2 < PSLEVDH1 .AND. NSREFDH < NMSMAX) THEN
      ZP1DH=MAX(2.0_JPRB*ZEPS,PSLEVDH1*YRVAB%VP00)
      ZP2DH=MIN(MAX(ZEPS,PSLEVDH2*YRVAB%VP00),ZP1DH-ZEPS)
      DO JLEVG=1,NFLEVG
        IF(STPRE(JLEVG) >= ZP1DH) THEN
          INSHDI(JLEVG)=NSMAX
          INMSHDI(JLEVG)=NMSMAX
        ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
          ZNMSR=((ZP1DH*(STPRE(JLEVG)-ZP2DH))/(STPRE(JLEVG)*(ZP1DH-ZP2DH)))*ZNMSMAXR &
           & +((ZP2DH*(STPRE(JLEVG)-ZP1DH))/(STPRE(JLEVG)*(ZP2DH-ZP1DH)))*ZNMSREFDHR
          INMSHDI(JLEVG)=NINT(ZNMSR**(1._JPRB/PREXPDH))
          INSHDI(JLEVG)=NINT((ZNSMAX/ZNMSMAX) * (ZNMSR**(1._JPRB/PREXPDH)))
        ELSE
          INSHDI(JLEVG)=INSREFDH
          INMSHDI(JLEVG)=INMSREFDH
        ENDIF
      ENDDO
      LLVCST=.FALSE.
    ELSE
      INSHDI(1:NFLEVG)=NSMAX
      INMSHDI(1:NFLEVG)=NMSMAX
      LLVCST=.TRUE.
    ENDIF

  ELSEIF (NMSMAX<NSMAX) THEN

    ZNSREFDH=REAL(NSREFDH,JPRB)
    ZNSMAX=REAL(NSMAX,JPRB)
    ZNMSMAX=REAL(NMSMAX,JPRB)
    ZNMSREFDH=ZNSREFDH*ZNMSMAX/ZNSMAX
    INMSREFDH=NINT(ZNMSREFDH)
    ZNSREFDHR=ZNSREFDH**PREXPDH
    ZNSMAXR=ZNSMAX**PREXPDH

    IF (PSLEVDH2 < PSLEVDH1 .AND. NSREFDH < NSMAX) THEN
      ZP1DH=MAX(2.0_JPRB*ZEPS,PSLEVDH1*YRVAB%VP00)
      ZP2DH=MIN(MAX(ZEPS,PSLEVDH2*YRVAB%VP00),ZP1DH-ZEPS)
      DO JLEVG=1,NFLEVG
        IF(STPRE(JLEVG) >= ZP1DH) THEN
          INSHDI(JLEVG)=NSMAX
          INMSHDI(JLEVG)=NMSMAX
        ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
          ZNSR=((ZP1DH*(STPRE(JLEVG)-ZP2DH))/(STPRE(JLEVG)*(ZP1DH-ZP2DH)))*ZNSMAXR &
           & +((ZP2DH*(STPRE(JLEVG)-ZP1DH))/(STPRE(JLEVG)*(ZP2DH-ZP1DH)))*ZNSREFDHR
          INSHDI(JLEVG)=NINT(ZNSR**(1._JPRB/PREXPDH))
          INMSHDI(JLEVG)=NINT((ZNMSMAX/ZNSMAX) * (ZNSR**(1._JPRB/PREXPDH)))
        ELSE
          INSHDI(JLEVG)=NSREFDH
          INMSHDI(JLEVG)=INMSREFDH
        ENDIF
      ENDDO
      LLVCST=.FALSE.
    ELSE
      INSHDI(1:NFLEVG)=NSMAX
      INMSHDI(1:NFLEVG)=NMSMAX
      LLVCST=.TRUE.
    ENDIF

  ELSEIF (NMSMAX==NSMAX) THEN

    ZNSREFDH=REAL(NSREFDH,JPRB)
    ZNSMAX=REAL(NSMAX,JPRB)
    ZNSREFDHR=ZNSREFDH**PREXPDH
    ZNSMAXR=ZNSMAX**PREXPDH

    IF (PSLEVDH2 < PSLEVDH1 .AND. NSREFDH < NSMAX) THEN
      ZP1DH=MAX(2.0_JPRB*ZEPS,PSLEVDH1*YRVAB%VP00)
      ZP2DH=MIN(MAX(ZEPS,PSLEVDH2*YRVAB%VP00),ZP1DH-ZEPS)
      DO JLEVG=1,NFLEVG
        IF(STPRE(JLEVG) >= ZP1DH) THEN
          INSHDI(JLEVG)=NSMAX
        ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
          ZNSR=((ZP1DH*(STPRE(JLEVG)-ZP2DH))/(STPRE(JLEVG)*(ZP1DH-ZP2DH)))*ZNSMAXR &
           & +((ZP2DH*(STPRE(JLEVG)-ZP1DH))/(STPRE(JLEVG)*(ZP2DH-ZP1DH)))*ZNSREFDHR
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
    INMSHDI(1:NFLEVG)=INSHDI(1:NFLEVG)

  ENDIF

ENDIF

KNSHD(:)=INSHDI(:)
KNMSHD(:)=INMSHDI(:)

!     ------------------------------------------------------------------

!*       2.    PRINTINGS.
!              ----------

WRITE(NULOUT,'(A)')
WRITE(NULOUT,'(A)') ' --- SUEHDVPN:'
WRITE(NULOUT,'(A)') ' VERTICAL PROFILES N(l) FOR HORIZONTAL DIFFUSION'
IF (LLVCST) THEN
  WRITE(NULOUT,'(A)') ' KNSHD=NSMAX at all levels '
  WRITE(NULOUT,'(A)') ' KNMSHD=NMSMAX at all levels '
ELSE
  WRITE(NULOUT,'(A)') ' * KNSHD:'
  WRITE(NULOUT,'(25(1X,I4))') (KNSHD(JLEVG),JLEVG=1,NFLEVG)
  WRITE(NULOUT,'(A)') ' * KNMSHD:'
  WRITE(NULOUT,'(25(1X,I4))') (KNMSHD(JLEVG),JLEVG=1,NFLEVG)
ENDIF
WRITE(NULOUT,'(A)')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHDVPN',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHDVPN
