SUBROUTINE JBFTOSQF(YDGEOMETRY,PSFILT,PSQSFILT)  

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMMP0   , ONLY : NPRTRW, NPRCIDS, MYSETW, MYSETV  
USE YOMTAG   , ONLY : MTAGFCE
USE MPL_MODULE


!**** *JBFTOSQF* - Square the filter used in the wavelet transform

!     Purpose. Square the filter in gridpoint. Get back in Legendre space after it 
!     --------
!               
!     ----------
!     Interface. CALL SUJBCOSU(...)
!     ----------

!     Explicit arguments :
!     -------------------- In/out : PCOVx    = covariances for parameter x
!     --------------------  In : PSFILT : filter in spectral space 
!     --------------------  OUT : PSQFILT : Square of the filter in gridpoint space convert in spectral space. 

!     Method.
!     -------

!     Reference. 

!     Author : Vincent Chabot (from sujbcosu.F90) 27-Aug-2015
!     --------

!     Modifications :
!     ---------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY

REAL(KIND=JPRB), INTENT(IN) :: PSFILT(0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB),INTENT(OUT) :: PSQSFILT(0:YDGEOMETRY%YRDIM%NSMAX)


!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPNM0(YDGEOMETRY%YRDIM%NDGNH,2*YDGEOMETRY%YRDIM%NSMAX),ZPNM0_TP(2*YDGEOMETRY%YRDIM%NSMAX,YDGEOMETRY%YRDIM%NDGNH)
REAL(KIND=JPRB) :: ZCORGP(YDGEOMETRY%YRDIM%NDGLG)
  
INTEGER(KIND=JPIM) :: IOF, JGL, JN
INTEGER(KIND=JPIM) :: JROC,ISENDSETA,IBFLEN,IMSGLEN,IRECV,ISEND,ITAG
REAL(KIND=JPRB) :: ZASY, ZSYM

LOGICAL :: LLEVI,LLEVN,LLEVZ

INTEGER(KIND=JPIM), EXTERNAL :: MYSENDSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"
#include "abor1.intfb.h"
#include "set2pe.intfb.h"

IF (LHOOK) CALL DR_HOOK('JBFTOSQF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG)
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

!        0. Prepare the Legendre polynomials

IBFLEN=NDGNH*(2*NSMAX)
ITAG=MTAGFCE+4
IF (MYSETW==NPROCM(0)) THEN
  ZPNM0(:,:)=0.0_JPRB
  CALL TRANS_INQ(PRPNM=ZPNM0(1:NDGNH,1:2*NSMAX))
  DO JROC=1,NPRTRW-1
    ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
    CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
    CALL MPL_SEND(ZPNM0(:,:),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
     & CDSTRING='JBFTOSQF:')  
  ENDDO
ELSE
  CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
  CALL MPL_RECV(ZPNM0(:,:),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='JBFTOSQF:')  
  IF (IMSGLEN/=IBFLEN) CALL ABOR1('JBFTOSQF : RECEIVED'//&
   & ' MESSAGE LENGTH OF WRONG SIZE')  
ENDIF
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

!          3.  Convert back to spectral repres. with direct Legendre transform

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


IF (LHOOK) CALL DR_HOOK('JBFTOSQF',1,ZHOOK_HANDLE)
END ASSOCIATE
END ASSOCIATE
END SUBROUTINE JBFTOSQF

