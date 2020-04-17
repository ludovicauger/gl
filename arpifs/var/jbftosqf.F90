SUBROUTINE JBFTOSQF(YDGEOMETRY,PSFILT,PSQSFILT)  

!**** *JBFTOSQF* - Square the filter used in the wavelet transform
!
!     Purpose. Square the filter in gridpoint. Get back in Legendre space after it 
!     --------
!               
!     ----------
!     Interface. CALL SUJBCOSU(...)
!     ----------
!
!     Explicit arguments :
!     -------------------- In/out : PCOVx    = covariances for parameter x
!     --------------------  In : PSFILT : filter in spectral space 
!     --------------------  OUT : PSQFILT : Square of the filter in gridpoint space convert in spectral space. 
!
!     Method.
!     -------
!
!     Reference. 
!
!     Author : Vincent Chabot (from sujbcosu.F90) 27-Aug-2015
!     --------
!
!     Modifications :
!     ---------------
!     03-2020 : corrections for cy46t1

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY

REAL(KIND=JPRB), INTENT(IN) :: PSFILT(0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB),INTENT(OUT) :: PSQSFILT(0:YDGEOMETRY%YRDIM%NSMAX)

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZPNM0(:,:),ZPNM0_TP(:,:)
REAL(KIND=JPRB) :: ZCORGP(YDGEOMETRY%YRDIM%NDGLG)
  
INTEGER(KIND=JPIM) :: ISPOLEGC
INTEGER(KIND=JPIM) :: IOF, JGL, JN
REAL(KIND=JPRB) :: ZASY, ZSYM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"

IF (LHOOK) CALL DR_HOOK('JBFTOSQF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV, YDMP=>YDGEOMETRY%YRMP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGNH=>YDDIM%NDGNH, NRESOL=>YDDIM%NRESOL, &
 & NSMAX=>YDDIM%NSMAX, &
 & NPROCM=>YDMP%NPROCM)

!     -----------------------------------------------------------------
!     Note the links with the notations of Courtier et al 97, part I :
!         zspec is the power spectrum = (2n+1)bn
!         bn = zspec/(2n+1) is the modal spectrum
!         fn = sqrt(2n+1)bn = zspec/sqrt(2n+1) is the representation
!                      with speree(fn)=gridpoint structure
!         fgscnm=sqrt( (2n+1)/zspec ) is the inverse square root
!         hn = sqrt(sqrt(2n+1)fn) = sqrt(zspec) is the repr of the convol sqrt
!         hn * hn = sqrt(2n+1)fn = zspec
!     here we want to mask speree(hn), rebuild zspec = hn^2 then fgscnm
!     -----------------------------------------------------------------

!      0. Prepare the Legendre polynomials

CALL TRANS_INQ(KRESOL=NRESOL,KSPOLEGL=ISPOLEGC)
ALLOCATE (ZPNM0(1:NDGNH,1:ISPOLEGC),ZPNM0_TP(1:ISPOLEGC,1:NDGNH))
ZPNM0(:,:)=0.0_JPRB
CALL TRANS_INQ(KRESOL=NRESOL,PRPNM=ZPNM0(1:NDGNH,1:ISPOLEGC))
ZPNM0_TP(:,:)=TRANSPOSE(ZPNM0(:,:))

!      1. Convert into gridpoint structure with inverse Legendre transform

WRITE(NULOUT,*)'Original filter in spectral',PSFILT
IOF=NSMAX+2
DO JGL=1,NDGNH
  ZSYM=0._JPRB
  ZASY=0._JPRB
  DO JN=0,NSMAX,2
    ZSYM=ZSYM+ZPNM0_TP(IOF-JN,JGL)*PSFILT(JN)*sqrt(REAL(2*JN+1,JPRB))
  ENDDO
  DO JN=1,NSMAX,2
    ZASY=ZASY+ZPNM0_TP(IOF-JN,JGL)*PSFILT(JN)*sqrt(REAL(2*JN+1,JPRB))
  ENDDO
  ZCORGP(JGL)=ZSYM+ZASY
  ZCORGP(NDGLG+1-JGL)=ZSYM-ZASY
ENDDO

!        2.  Square the gridpoint structure

ZCORGP(:)=ZCORGP(:)*ZCORGP(:)

!        3.  Convert back to spectral repres. with direct Legendre transform

IOF=NSMAX+2
PSQSFILT(:)=0.0_JPRB
DO JGL=1,NDGLG/2
  ZSYM=ZCORGP(JGL)+ZCORGP(NDGLG+1-JGL)
  ZASY=ZCORGP(JGL)-ZCORGP(NDGLG+1-JGL)
  DO JN=0,NSMAX,2
    PSQSFILT(JN)=PSQSFILT(JN)+YDCSGLEG%RW(JGL)*ZPNM0_TP(IOF-JN,JGL)*ZSYM/sqrt(REAL(2*JN+1,JPRB))
  ENDDO
  DO JN=1,NSMAX,2
    PSQSFILT(JN)=PSQSFILT(JN)+YDCSGLEG%RW(JGL)*ZPNM0_TP(IOF-JN,JGL)*ZASY/sqrt(REAL(2*JN+1,JPRB))
  ENDDO
ENDDO

! Filter the output filter 
DO JN=0,NSMAX 
  IF ( abs(PSQSFILT(JN)) < 1E-12_JPRB) PSQSFILT(JN)=0.0_JPRB
ENDDO  
WRITE(NULOUT,*)'Filter out in spectral space ', PSQSFILT

!     ------------------------------------------------------------------

DEALLOCATE (ZPNM0,ZPNM0_TP)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JBFTOSQF',1,ZHOOK_HANDLE)
END SUBROUTINE JBFTOSQF

