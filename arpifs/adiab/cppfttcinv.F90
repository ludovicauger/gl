SUBROUTINE CPPFTTCINV(YDGEOMETRY,KGL1,KGL2,KOFF,&
 & PBASCO,PBASSI,PFORADTC,PFOAC,PRADTC,PAC)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LRPLANE, LRGPTCNORM
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYSETB
USE MODULE_RADTC_MIX, ONLY : YM_RADTC

!**** *CPPFTTCINV - Inverse slow Fourier transforms for transmission coefficients
!                   MF physics-dynamics interface, level 1

!     Purpose.
!     --------

!     Inverse slow Fourier transforms for transmission coefficients.

!     Since the 'Fourier' fit can create overshoots and undershoots,
!     the natural bounds for the transmission coefficients
!     (0 and 1 excepted for a subset of fields of the variable 'AC'
!     which are between -1 and 0) can be not conserved and a reset
!     between 0 and 1 (resp. -1 and 0) for positive (resp. negative)
!     coefficients is generally necessary.

!**   Interface.
!     ----------
!        *CALL* *CPPFTTCINV(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KGL1      - lower DM-local latitude for this NPROMM-packet.
!          KGL2      - upper DM-local latitude for this NPROMM-packet.
!          KOFF      - index offset between NPROMM-arrays and NGPTOT-arrays.
!          PBASCO    - basis of cosinus.
!          PBASSI    - basis of sinus.

!          == Fourier coefficients values ==
!          PFORADTC  - Radiation transmission coeffs other than Curtis matrix.
!          PFOAC     - Curtis matrix for thermal radiation for clear sky.

!        OUTPUT:
!          == Grid-point values ==
!          PRADTC    - Radiation transmission coeffs other than Curtis matrix.
!          PAC       - Curtis matrix for thermal radiation for clear sky.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!        MXMAOP,GPTCNORM

!     Reference.
!     ----------

!     Author.
!     -------
!      K. YESSAD (CNRM/GMAP).
!      Original : FEB 1999

!     Modifications.
!     --------------
!      27 Aug 2002 by K. YESSAD: bug correction.
!      23 Oct 2002 by K. YESSAD: bound coefficients between 0 and 1
!       (resp. -1 and 0) for positive (resp. negative) coefficients.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Feb 2010): use YM_RADTC, PFORADTC and PRADTC.
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBASCO(YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NPROMM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBASSI(YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NPROMM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORADTC(YDGEOMETRY%YRDIMV%NFLEVG,0:2*YDGEOMETRY%YRDIM%NTCMAX,YM_RADTC%NDIM,KGL1:KGL2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFOAC((YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1), &
 & 0:2*YDGEOMETRY%YRDIM%NTCMAX,KGL1:KGL2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRADTC(YDGEOMETRY%YRDIM%NPROMM,YDGEOMETRY%YRDIMV%NFLEVG,YM_RADTC%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAC(YDGEOMETRY%YRDIM%NPROMM,(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1)) 

! ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFLEVG,IGLG,IDEB,IFIN,ILONGG,INUMF,IROF0
INTEGER(KIND=JPIM) :: JGL,JLEV,JLON,JM,JF
INTEGER(KIND=JPIM) :: IIROF0(YDGEOMETRY%YRDIM%NDGLG)
INTEGER(KIND=JPIM) :: ILONGE(YDGEOMETRY%YRDIM%NDGLG)

LOGICAL :: LLB,LLGPTCNORM

REAL(KIND=JPRB) :: ZFOITC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1), &
 & YDGEOMETRY%YRDIM%NTCMAX)
REAL(KIND=JPRB) :: ZFORTC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1), &
 & YDGEOMETRY%YRDIM%NTCMAX)
REAL(KIND=JPRB) :: ZGPTC(YDGEOMETRY%YRDIM%NDLSUR,YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1) &
 & *(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZGPITC(YDGEOMETRY%YRDIM%NDLSUR,YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1) &
 & *(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZGPRTC(YDGEOMETRY%YRDIM%NDLSUR,YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1) &
 & *(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZMOTC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "mxmaop.h"

#include "gptcnorm.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPPFTTCINV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDLON=>YDDIM%NDLON, NDLSUR=>YDDIM%NDLSUR, &
 & NPROMM=>YDDIM%NPROMM, NTCMAX=>YDDIM%NTCMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NLOENG=>YDGEM%NLOENG, NMENTC=>YDGEM%NMENTC, NSTAGP=>YDGEM%NSTAGP, &
 & NTSTAGP=>YDGEM%NTSTAGP, &
 & MYLATS=>YDMP%MYLATS, NONL=>YDMP%NONL, NPTRFLOFF=>YDMP%NPTRFLOFF)

! ------------------------------------------------------------------

!*  1. PRELIMINARY SET TO ZERO.
!   ---------------------------

PRADTC=0.0_JPRB
PAC=0.0_JPRB

! ------------------------------------------------------------------

!*  2. FOR EACH LATITUDE: MEMORY TRANSFERS AND TRANSFORMS.
!   ------------------------------------------------------

LLGPTCNORM=LRGPTCNORM(1).OR.LRGPTCNORM(2).OR.LRGPTCNORM(3)

! * reset positive (resp. negative) fields between 0 and 1 (resp. -1 and 0).
LLB=(NTCMAX>0).AND.(NTCMAX <= NDLON/2)

DO JGL=KGL1,KGL2

  IGLG=MYLATS(JGL)
  IF (LRPLANE) THEN
    IROF0=NTSTAGP(JGL)-KOFF
  ELSE
    IROF0=NSTAGP(JGL)-KOFF
  ENDIF

! * for ALADIN: ILONGG includes the extension zone.
  ILONGG=NONL(NPTRFLOFF+JGL,MYSETB)

  IDEB=MAX(1,IROF0+1)
  IFIN=MIN(NPROMM,IROF0+ILONGG)
  IIROF0(IGLG)=IDEB-1
  ILONGE(IGLG)=IFIN-IDEB+1

  ZMOTC=0.0_JPRB
  ZFORTC=0.0_JPRB
  ZFOITC=0.0_JPRB

!*      2.1 MEMORY TRANSFERS FOR FOURIER COEFFICIENTS ARRAYS.

  INUMF=0 

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    ZMOTC(INUMF+1:INUMF+NFLEVG)=PFORADTC(1:NFLEVG,0,JF,JGL)
!OCL NOVREC
    DO JM=1,NMENTC(IGLG)
      ZFORTC(INUMF+1:INUMF+NFLEVG,JM)=PFORADTC(1:NFLEVG,2*JM-1,JF,JGL)
      ZFOITC(INUMF+1:INUMF+NFLEVG,JM)=PFORADTC(1:NFLEVG,2*JM  ,JF,JGL)
    ENDDO
    INUMF=INUMF+NFLEVG
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  ZMOTC(INUMF+1:INUMF+IFLEVG)=PFOAC(1:IFLEVG,0,JGL)
!OCL NOVREC
  DO JM=1,NMENTC(IGLG)
    ZFORTC(INUMF+1:INUMF+IFLEVG,JM)=PFOAC(1:IFLEVG,2*JM-1,JGL)
    ZFOITC(INUMF+1:INUMF+IFLEVG,JM)=PFOAC(1:IFLEVG,2*JM  ,JGL)
  ENDDO
  INUMF=INUMF+(NFLEVG+1)*(NFLEVG+1)

!*      2.2 INVERSE FOURIER TRANSFORM.

! * Pre-multiply real part by factor 2 (= discretisation
!   of the average of 1/PBASCO**2 on a latitude) for 
!   zonal wave numbers between 1 and nloeng(iglg)/2-1.
!   For jm=nloeng(iglg)/2 the discretisation of the average of
!   1/PBASCO**2 on a latitude yields 1 so nothing to do.
  IF (NTCMAX >= 1) THEN
    DO JM=1,MIN(NMENTC(IGLG),NLOENG(IGLG)/2-1)
      ZFORTC(1:INUMF,JM)=2.0_JPRB*ZFORTC(1:INUMF,JM)
    ENDDO
  ENDIF

! * Pre-multiply imaginary part by factor 2 (= discretisation
!   of the average of 1/PBASSI**2 on a latitude) for 
!   zonal wave numbers between 1 and nloeng(iglg)/2-1.
!   For jm=nloeng(iglg)/2 the imaginary part is normally zero
!   and is reset to zero for caution.
  IF (NTCMAX >= 1) THEN
    DO JM=1,MIN(NMENTC(IGLG),NLOENG(IGLG)/2-1)
      ZFOITC(1:INUMF,JM)=2.0_JPRB*ZFOITC(1:INUMF,JM)
    ENDDO
    IF (NMENTC(IGLG) == NLOENG(IGLG)/2) ZFOITC(1:INUMF,NLOENG(IGLG)/2)=0.0_JPRB
  ENDIF

! * Real part (ZGPRTC = transp(PBASCO) times ZFORTC) for m > 1.
  ZGPRTC=0.0_JPRB
  IF (NTCMAX >= 1) THEN
    CALL MXMAOP(PBASCO(1,IDEB),NTCMAX,1,ZFORTC(1,1),INUMF,1,&
     & ZGPRTC(1,1),1,NDLSUR,ILONGE(IGLG),NMENTC(IGLG),INUMF)  
  ENDIF
! * Imaginary part (ZGPITC = - transp(PBASSI) times ZFOITC) for m > 1.
  ZGPITC=0.0_JPRB
  IF (NTCMAX >= 1) THEN
    CALL MXMAOP(PBASSI(1,IDEB),NTCMAX,1,ZFOITC(1,1),INUMF,1,&
     & ZGPITC(1,1),1,NDLSUR,ILONGE(IGLG),NMENTC(IGLG),INUMF)  
    ZGPITC=-ZGPITC
  ENDIF
! * Compute grid-point value.
  ZGPTC=0.0_JPRB
  DO JLON=1,ILONGE(IGLG)
    ZGPTC(JLON,1:INUMF)=ZMOTC(1:INUMF)+ZGPRTC(JLON,1:INUMF)+ZGPITC(JLON,1:INUMF)
  ENDDO

!*  2.3 MEMORY TRANSFERS FOR GRID-POINT ARRAYS.
!       NORMS IF REQUIRED.

  INUMF=0 

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    DO JLEV=1,NFLEVG
      PRADTC(IDEB:IFIN,JLEV,JF)=ZGPTC(1:ILONGE(IGLG),INUMF+JLEV)
    ENDDO
    IF (LLGPTCNORM) THEN
      CALL GPTCNORM(LRGPTCNORM,NULOUT,NFLEVG,IGLG,IGLG,NPROMM,&
       & NDLSUR,IIROF0(IGLG),ILONGE(IGLG),'  '//YM_RADTC%CLNAME(JF),PRADTC(1,1,JF))  
    ENDIF
    IF (LLB) THEN
      PRADTC(IDEB:IFIN,1:NFLEVG,JF)=MAX(0.0_JPRB,MIN(1.0_JPRB,PRADTC(IDEB:IFIN,1:NFLEVG,JF)))
      IF (LLGPTCNORM) THEN
        CALL GPTCNORM(LRGPTCNORM,NULOUT,NFLEVG,IGLG,IGLG,NPROMM,&
         & NDLSUR,IIROF0(IGLG),ILONGE(IGLG),'B '//YM_RADTC%CLNAME(JF),PRADTC(1,1,JF))  
      ENDIF
    ENDIF
    INUMF=INUMF+NFLEVG
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  DO JLEV=1,IFLEVG
    PAC(IDEB:IFIN,JLEV)=ZGPTC(1:ILONGE(IGLG),INUMF+JLEV)
  ENDDO
  IF (LLGPTCNORM) THEN
    CALL GPTCNORM(LRGPTCNORM,NULOUT,IFLEVG,IGLG,IGLG,NPROMM,&
     & NDLSUR,IIROF0(IGLG),ILONGE(IGLG),'  AC   ',PAC)  
  ENDIF
  IF (LLB) THEN
    DO JLEV=1,IFLEVG
      IF (ZMOTC(INUMF+JLEV) < 0._JPRB) THEN
        PAC(IDEB:IFIN,JLEV)=MAX(-1._JPRB,MIN(0.0_JPRB,PAC(IDEB:IFIN,JLEV)))
      ELSE
        PAC(IDEB:IFIN,JLEV)=MAX(0.0_JPRB,MIN(1.0_JPRB,PAC(IDEB:IFIN,JLEV)))
      ENDIF
    ENDDO
    IF (LLGPTCNORM) THEN
      CALL GPTCNORM(LRGPTCNORM,NULOUT,IFLEVG,IGLG,IGLG,NPROMM,&
       & NDLSUR,IIROF0(IGLG),ILONGE(IGLG),'B AC   ',PAC)  
    ENDIF
  ENDIF
  INUMF=INUMF+IFLEVG

ENDDO

! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPPFTTCINV',1,ZHOOK_HANDLE)
END SUBROUTINE CPPFTTCINV
