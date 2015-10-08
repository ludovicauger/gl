SUBROUTINE CPPFTTCDIR(YDGEOMETRY,KGL1,KGL2,KOFF,&
 & PBASCO,PBASSI,PRADTC,PAC,PFORADTC,PFOAC)  

!**** *CPPFTTCDIR - Direct slow Fourier transforms for transmission coefficients
!                   MF physics-dynamics interface, level 1

!     Purpose.
!     --------

!     Direct slow Fourier transforms for transmission coefficients.
!     Can be used only when the NPROMM-packets contain complete latitudes.

!     This routine can compute a temporal average of Fourier coefficients,
!     which is more useful and representative of a good input to simplified
!     radiation, than an instantaneous field (which contains fast evoluting
!     small scale features).
!     In this case one assumes that:
!     - the first call of CPPFTTCDIR is done for NSTEP=1;
!       for this call the Fourier coefficients are setup to zero.
!     - the last call of CPPFTTCDIR is done for NSTEP=NSTOP-1;
!       for this call the sum of Fourier coefficients is divided
!       by NSTOP-1, that provides the temporal average.
!     - for all timesteps between 1 and NSTOP-1, the direct transforms
!       are done and added to the previous ones. 

!**   Interface.
!     ----------
!        *CALL* *CPPFTTCDIR(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KGL1      - lower DM-local latitude for this NPROMM-packet.
!          KGL2      - upper DM-local latitude for this NPROMM-packet.
!          KOFF      - index offset between NPROMM-arrays and NGPTOT-arrays.
!          PBASCO    - basis of cosinus.
!          PBASSI    - basis of sinus.

!          == Grid-point values ==
!          PRADTC    - Radiation transmission coeffs other than Curtis matrix.
!          PAC       - Curtis matrix for thermal radiation for clear sky.

!        INPUT/OUTPUT (OUTPUT if NSTEP=1):
!          == Fourier coefficients values ==
!          PFORADTC  - Radiation transmission coeffs other than Curtis matrix.
!          PFOAC     - Curtis matrix for thermal radiation for clear sky.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!        MXMAOP,GPTCNORM
!        ETIBIHIE for ALADIN.

!     Reference.
!     ----------

!     Author.
!     -------
!      K. YESSAD (CNRM/GMAP).
!      Original : FEB 1999

!     Modifications.
!     --------------
!      27 Aug 2002 by K. YESSAD: bug correction.
!      K. YESSAD (10-2002): allow to compute a temporal
!       average of transmission coefficients.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A. Stanesic   18-Apr-2008 Externalise biperiodicisation
!      K.Yessad (Feb 2010): use YM_RADTC, PFORADTC and PRADTC.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LRPLANE, LRGPTCNORM
USE YOMRIP   , ONLY : YRRIP
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYSETB
USE MODULE_RADTC_MIX, ONLY : YM_RADTC

! ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBASCO(YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NPROMM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBASSI(YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NPROMM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRADTC(YDGEOMETRY%YRDIM%NPROMM,YDGEOMETRY%YRDIMV%NFLEVG,YM_RADTC%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAC(YDGEOMETRY%YRDIM%NPROMM,(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1)) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFORADTC(YDGEOMETRY%YRDIMV%NFLEVG,0:2*YDGEOMETRY%YRDIM%NTCMAX,YM_RADTC%NDIM,KGL1:KGL2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFOAC((YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1), &
 & 0:2*YDGEOMETRY%YRDIM%NTCMAX,KGL1:KGL2) 

! ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IFLEVG,IGLG,ILONG,INUMF,IROF0,INSTEP_DEB,INSTEP_FIN
INTEGER(KIND=JPIM) :: JGL,JLEV,JLON,JM,JF
INTEGER(KIND=JPIM) :: ILONGG(YDGEOMETRY%YRDIM%NDGLG)
INTEGER(KIND=JPIM) :: IARR0(YDGEOMETRY%YRDIM%NDGLG)

LOGICAL :: LLGPTCNORM

REAL(KIND=JPRB) :: ZFOITC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1), &
 & YDGEOMETRY%YRDIM%NTCMAX)
REAL(KIND=JPRB) :: ZFORTC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1), &
 & YDGEOMETRY%YRDIM%NTCMAX)
REAL(KIND=JPRB) :: ZGPTC(YDGEOMETRY%YRDIM%NDLSUR,YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1) &
 & *(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZMOTC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZNUM,ZUS_NUMBERSTEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "mxmaop.h"
#include "etibihie.h"

#include "gptcnorm.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPPFTTCDIR',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDLSUR=>YDDIM%NDLSUR, NDLUNL=>YDDIM%NDLUNL, &
 & NDLUXG=>YDDIM%NDLUXG, NDLUXL=>YDDIM%NDLUXL, NPROMM=>YDDIM%NPROMM, &
 & NTCMAX=>YDDIM%NTCMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NMENTC=>YDGEM%NMENTC, NSTAGP=>YDGEM%NSTAGP, NTSTAGP=>YDGEM%NTSTAGP, &
 & MYLATS=>YDMP%MYLATS, NONL=>YDMP%NONL, NPTRFLOFF=>YDMP%NPTRFLOFF, &
 & NSTOP=>YRRIP%NSTOP)

! ------------------------------------------------------------------

!*  1. PRELIMINARY SET TO ZERO.
!   ---------------------------

INSTEP_DEB=1
INSTEP_FIN=NSTOP-1

IF (NSTEP == INSTEP_DEB) THEN
  PFORADTC=0.0_JPRB
  PFOAC=0.0_JPRB
ENDIF
IARR0(:)=0

! ------------------------------------------------------------------

!*  2. FOR EACH LATITUDE: MEMORY TRANSFERS AND TRANSFORMS.
!   ------------------------------------------------------

LLGPTCNORM=LRGPTCNORM(1).OR.LRGPTCNORM(2).OR.LRGPTCNORM(3)

DO JGL=KGL1,KGL2

  IGLG=MYLATS(JGL)
  IF (LRPLANE) THEN
    IROF0=NTSTAGP(JGL)-KOFF
  ELSE
    IROF0=NSTAGP(JGL)-KOFF
  ENDIF

! * for ALADIN: ILONG does not include the extension zone, ILONGG includes it.
!   for ARPEGE ILONGG=ILONG.
  ILONGG(IGLG)=NONL(NPTRFLOFF+JGL,MYSETB)
  IF (LRPLANE) THEN
    ILONG=NDLUXL(NPTRFLOFF+JGL,MYSETB)-NDLUNL(NPTRFLOFF+JGL,MYSETB)+1  
  ELSE
    ILONG=ILONGG(IGLG)
  ENDIF

  ZGPTC=0.0_JPRB

!*  2.1 MEMORY TRANSFERS FOR GRID-POINT ARRAYS.

  INUMF=0 

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    DO JLEV=1,NFLEVG
      ZGPTC(1:ILONG,INUMF+JLEV)=PRADTC(IROF0+1:IROF0+ILONG,JLEV,JF)
    ENDDO
    IF (LRPLANE) THEN
      CALL ETIBIHIE(ILONGG(IGLG),1,NFLEVG,NDLUXG,1,1, &
       & NDLSUR,ZGPTC(1,INUMF+1),.TRUE.,.FALSE.,0)  
    ENDIF
    IF (LLGPTCNORM) THEN
      CALL GPTCNORM(LRGPTCNORM,NULOUT,NFLEVG,IGLG,IGLG,NDLSUR,NDLSUR,&
       & IARR0(IGLG),ILONGG(IGLG),'  '//YM_RADTC%CLNAME(JF),ZGPTC(1,INUMF+1))  
    ENDIF
    INUMF=INUMF+NFLEVG
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  DO JLEV=1,IFLEVG
    ZGPTC(1:ILONG,INUMF+JLEV)=PAC(IROF0+1:IROF0+ILONG,JLEV)
  ENDDO
  IF (LRPLANE) THEN
    CALL ETIBIHIE(ILONGG(IGLG),1,IFLEVG,NDLUXG,1,1, &
     & NDLSUR,ZGPTC(1,INUMF+1),.TRUE.,.FALSE.,0)  
  ENDIF
  IF (LLGPTCNORM) THEN
    CALL GPTCNORM(LRGPTCNORM,NULOUT,IFLEVG,IGLG,IGLG,NDLSUR,NDLSUR,&
     & IARR0(IGLG),ILONGG(IGLG),'  AC   ',ZGPTC(1,INUMF+1))  
  ENDIF
  INUMF=INUMF+IFLEVG

!*  2.2 DIRECT FOURIER TRANSFORM.

! * Zonal mean.
  ZNUM=1.0_JPRB/REAL(ILONGG(IGLG),JPRB)
  INUMF=YM_RADTC%NDIM*NFLEVG+(NFLEVG+1)*(NFLEVG+1)
  ZMOTC(1:INUMF)=0.0_JPRB
  DO JLON=1,ILONGG(IGLG)
    ZMOTC(1:INUMF)=ZMOTC(1:INUMF)+ZGPTC(JLON,1:INUMF)
  ENDDO
  ZMOTC(1:INUMF)=ZMOTC(1:INUMF)*ZNUM

! * Real part (ZFORTC = PBASCO times ZGPTC) for m > 1.
  ZFORTC=0.0_JPRB
  IF (NTCMAX >= 1) THEN
    CALL MXMAOP(PBASCO(1,IROF0+1),1,NTCMAX,&
     & ZGPTC(1,1),1,NDLSUR,ZFORTC(1,1),INUMF,1,&
     & NMENTC(IGLG),ILONGG(IGLG),INUMF)  
    ZFORTC=ZFORTC/REAL(ILONGG(IGLG),JPRB)
  ENDIF
! * Imaginary part (ZFOITC = - PBASSI times ZGPTC) for m > 1.
  ZFOITC=0.0_JPRB
  IF (NTCMAX >= 1) THEN
    CALL MXMAOP(PBASSI(1,IROF0+1),1,NTCMAX,&
     & ZGPTC(1,1),1,NDLSUR,ZFOITC(1,1),INUMF,1,&
     & NMENTC(IGLG),ILONGG(IGLG),INUMF)  
    ZFOITC=-ZFOITC/REAL(ILONGG(IGLG),JPRB)
  ENDIF

!*  2.3 MEMORY TRANSFERS FOR FOURIER COEFFICIENTS ARRAYS.

  INUMF=0 

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    PFORADTC(1:NFLEVG,0,JF,JGL)=&
     & PFORADTC(1:NFLEVG,0,JF,JGL)+ZMOTC(INUMF+1:INUMF+NFLEVG)
!OCL NOVREC
    DO JM=1,NMENTC(IGLG)
      PFORADTC(1:NFLEVG,2*JM-1,JF,JGL)=&
       & PFORADTC(1:NFLEVG,2*JM-1,JF,JGL)+ZFORTC(INUMF+1:INUMF+NFLEVG,JM)  
      PFORADTC(1:NFLEVG,2*JM  ,JF,JGL)=&
       & PFORADTC(1:NFLEVG,2*JM  ,JF,JGL)+ZFOITC(INUMF+1:INUMF+NFLEVG,JM)  
    ENDDO
    INUMF=INUMF+NFLEVG
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  PFOAC(1:IFLEVG,0,JGL)=PFOAC(1:IFLEVG,0,JGL)+ZMOTC(INUMF+1:INUMF+IFLEVG)
!OCL NOVREC
  DO JM=1,NMENTC(IGLG)
    PFOAC(1:IFLEVG,2*JM-1,JGL)=&
     & PFOAC(1:IFLEVG,2*JM-1,JGL)+ZFORTC(INUMF+1:INUMF+IFLEVG,JM)  
    PFOAC(1:IFLEVG,2*JM  ,JGL)=&
     & PFOAC(1:IFLEVG,2*JM  ,JGL)+ZFOITC(INUMF+1:INUMF+IFLEVG,JM)  
  ENDDO
  INUMF=INUMF+(NFLEVG+1)*(NFLEVG+1)

ENDDO

! ------------------------------------------------------------------

!*  3. FINAL DIVISION BY THE NUMBER OF TIMESTEPS.
!   ---------------------------------------------

ZUS_NUMBERSTEPS=1.0_JPRB/REAL(INSTEP_FIN-INSTEP_DEB+1,JPRB)

IF (NSTEP == INSTEP_FIN) THEN
  PFORADTC=PFORADTC*ZUS_NUMBERSTEPS
  PFOAC=PFOAC*ZUS_NUMBERSTEPS
ENDIF

! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPPFTTCDIR',1,ZHOOK_HANDLE)
END SUBROUTINE CPPFTTCDIR
