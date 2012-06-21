SUBROUTINE SUSPECTCFOUSM

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LRFOUTCNORM,  LELAM
USE YOMDIM   , ONLY : NTCMAX   ,NDGLG    ,NFLEVG   ,NDGUNG   &
          &,NDGUXG
USE YOMFOUTC , ONLY : RFORAB3C ,RFORAB4C ,RFORAB6C ,RFORAB3N &
          &,RFORAB4N ,RFORAB6N ,RFORAT1C ,RFORAT2C ,RFORAT3C &
          &,RFORAT4C ,RFORAT5C ,RFORAT1N ,RFORAT2N ,RFORAT3N &
          &,RFORAT4N ,RFORAT5N ,RFOCOR   ,RFOAC
USE YOMLUN   , ONLY : NTCSR    ,NULOUT
USE YOMGEM   , ONLY : RC2P1    ,RC2M1    ,RSTRET
USE YOMLEG   , ONLY : RW       ,RMU

#ifdef DOC

!**** *SUSPECTCFOUSM* - READS FOURIER COEFFICIENTS OF TRANSMISSION COEFFICIENTS
!                       ON A LFI FILE. SHARED MEMORY CODE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUSPECTCFOUSM(.....)*

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls some LFI routines.
!       Calls FOUTCNORM.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP). 

!     Modifications.
!     --------------
!        Original : FEB 1999
!        Modified 99-07-21 by K. YESSAD: replace the Curtis matrix by a
!         horizontally constant field to be consistent with the new
!         simplified physics, even if the file read has a horizontally
!         variable one.
!        Modified by G> Radnoti 99/11/07  ALADIN geometry

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * LOCAL INTEGER:
INTEGER_M :: IERR
INTEGER_M :: IFLEVG
INTEGER_M :: ILEN
INTEGER_M :: ILENAC
INTEGER_M :: INAR
INTEGER_M :: INARFIELDS
INTEGER_M :: INARFRAME
INTEGER_M :: INARI
INTEGER_M :: INDGLG
INTEGER_M :: INFLEVG
INTEGER_M :: INIMES
INTEGER_M :: INTCMAX
INTEGER_M :: IREP
INTEGER_M :: IRP
INTEGER_M :: JGLG
INTEGER_M :: IGLN
INTEGER_M :: IGLX
INTEGER_M :: INDGUNG
INTEGER_M :: INDGUXG

! * LOCAL LOGICAL:
LOGICAL :: LLFOUTCNORM
LOGICAL :: LLIMST

! * LOCAL REAL:
REAL_B :: ZDEN
REAL_B :: ZNUM((NFLEVG+1)*(NFLEVG+1))
REAL_B :: ZW(NDGLG)

! ------------------------------------------------------------------

! 1/ Preliminary initialisations:

IRP=0
INARI=0
IF (LELAM) THEN
  INARFRAME=5
ELSE
  INARFRAME=3
ENDIF
INARFIELDS=18
INAR=INARFRAME+INARFIELDS
LLIMST=.FALSE.
INIMES=1

! ------------------------------------------------------------------

! 2/ Opens file:

CALL LFIOUV(IRP,NTCSR,.TRUE.,'FOUTC','UNKNOWN',.TRUE.,LLIMST,INIMES,INAR,INARI)

! ------------------------------------------------------------------

! 3/ Reads frame and compare to model variables:

CALL LFIINTLEC(IRP,NTCSR,'NTCMAX',INTCMAX,1)
CALL LFIINTLEC(IRP,NTCSR,'NDGLG',INDGLG,1)
CALL LFIINTLEC(IRP,NTCSR,'NFLEVG',INFLEVG,1)
IF (LELAM) THEN
 CALL LFIINTLEC(IRP,NTCSR,'NDGUNG',INDGUNG,1) 
 CALL LFIINTLEC(IRP,NTCSR,'NDGUXG',INDGUXG,1)
ENDIF
IERR=0
IF (INTCMAX /= NTCMAX) THEN
  WRITE (NULOUT,'(A,I4,A,I4,A)') &
   &' INCONSISTENCY BETWEEN TRUNCATION READ ON FILE (=', &
   &INTCMAX, &
   &') AND NTCMAX (=',NTCMAX,').'
  IERR=IERR+1
ENDIF
IF (INDGLG /= NDGLG) THEN
  WRITE (NULOUT,'(A,I4,A,I4,A)') &
   &' INCONSISTENCY BETWEEN NUMBER OF LATITUDES READ ON FILE (=', &
   &INDGLG, &
   &') AND NDGLG (=',NDGLG,').'
  IERR=IERR+1
ENDIF
IF (INFLEVG /= NFLEVG) THEN
  WRITE (NULOUT,'(A,I4,A,I4,A)') &
   &' INCONSISTENCY BETWEEN NUMBER OF LAYERS READ ON FILE (=', &
   &INFLEVG, &
   &') AND NFLEVG (=',NFLEVG,').'
  IERR=IERR+1
ENDIF
IF (LELAM) THEN
 IF (INDGUNG /= NDGUNG) THEN
  WRITE (NULOUT,'(A,I4,A,I4,A)') &
   &' INCONSISTENCY BETWEEN INDGUNG  (=', &
   &INDGUNG, &
   &') AND NDGUNG (=',NDGUNG,').'
  IERR=IERR+1
 ENDIF
 IF (INDGUXG /= NDGUXG) THEN
  WRITE (NULOUT,'(A,I4,A,I4,A)') &
   &' INCONSISTENCY BETWEEN INDGUXG  (=', &
   &INDGUXG, &
   &') AND NDGUXG (=',NDGUXG,').'
  IERR=IERR+1
 ENDIF
ENDIF
IF (IERR > 0) THEN
  CALL ABOR1(' SUSPECTCFOUSM: ABOR1 CALLED')
ENDIF

! ------------------------------------------------------------------

! 4/ Reads fields:

IGLN=MAX(1,NDGUNG)
IGLX=MIN(NDGLG,NDGUXG)
ILEN=(IGLX-IGLN+1)*(1+2*NTCMAX)*NFLEVG
ILENAC=(IGLX-IGLN+1)*(1+2*NTCMAX)*(NFLEVG+1)*(NFLEVG+1)
IREP=0

! * clear-sky parallel/diffuse reflectivity.
RFORAB3C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAB3C',RFORAB3C(1,0,IGLN),ILEN)

! * clear-sky diffuse transmissivity.
RFORAB4C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAB4C',RFORAB4C(1,0,IGLN),ILEN)

! * clear-sky diffuse reflectivity.
RFORAB6C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAB6C',RFORAB6C(1,0,IGLN),ILEN)

! * cloudy parallel/diffuse reflectivity.
RFORAB3N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAB3N',RFORAB3N(1,0,IGLN),ILEN)

! * cloudy diffuse transmissivity.
RFORAB4N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAB4N',RFORAB4N(1,0,IGLN),ILEN)

! * cloudy diffuse reflectivity.
RFORAB6N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAB6N',RFORAB6N(1,0,IGLN),ILEN)

! * clear-sky parallel transmissivity.
RFORAT1C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT1C',RFORAT1C(1,0,IGLN),ILEN)

! * clear-sky parallel/diffuse transmissivity.
RFORAT2C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT2C',RFORAT2C(1,0,IGLN),ILEN)

! * clear-sky parallel/diffuse reflectivity.
RFORAT3C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT3C',RFORAT3C(1,0,IGLN),ILEN)

! * clear-sky diffuse transmissivity.
RFORAT4C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT4C',RFORAT4C(1,0,IGLN),ILEN)

! * clear-sky diffuse reflectivity.
RFORAT5C=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT5C',RFORAT5C(1,0,IGLN),ILEN)

! * cloudy parallel transmissivity.
RFORAT1N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT1N',RFORAT1N(1,0,IGLN),ILEN)

! * cloudy parallel/diffuse transmissivity.
RFORAT2N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT2N',RFORAT2N(1,0,IGLN),ILEN)

! * cloudy parallel/diffuse reflectivity.
RFORAT3N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT3N',RFORAT3N(1,0,IGLN),ILEN)

! * cloudy diffuse transmissivity.
RFORAT4N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT4N',RFORAT4N(1,0,IGLN),ILEN)

! * cloudy diffuse reflectivity.
RFORAT5N=_ZERO_
CALL LFILEC(IREP,NTCSR,'RAT5N',RFORAT5N(1,0,IGLN),ILEN)

! * correction for cloudiness for thermal radiation.
RFOCOR=_ZERO_
CALL LFILEC(IREP,NTCSR,'COR',RFOCOR(1,0,IGLN),ILEN)

! * Curtis matrix for thermal radiation for clear sky.
RFOAC=_ZERO_
CALL LFILEC(IREP,NTCSR,'AC',RFOAC(1,0,IGLN),ILENAC)

! ------------------------------------------------------------------

! 4bis/ Particuliar treatment for the Curtis matrix:

! * The file which provides the Curtis matrix can contain a horizontally
!   variable one. Since the new simplified physics now uses a horizontally
!   constant one, one has to compute the horizontal average of this field and
!   reset RFOAC with this constant field; in practical that means that:
!   - all the non-zero zonal wavenumbers of RFOAC will be reset to zero.
!   - all the zero zonal wavenumbers of RFOAC will be reset with a constant
!     equal to the horizontal average.
!   - the weights used to compute the average are consistent with the
!     ones used in the physics (Gaussian weights + mapping factor).

! * reset the non-zero zonal wavenumbers coefficients to zero:
RFOAC(1:(NFLEVG+1)*(NFLEVG+1),1:2*NTCMAX,IGLN:IGLX)=_ZERO_

! * computes the average:
DO JGLG=IGLN,IGLX
  ZW(JGLG)=4._JPRB*RSTRET*RSTRET*RW(JGLG)&
   &/((RC2P1+RMU(JGLG)*RC2M1)*(RC2P1+RMU(JGLG)*RC2M1))
ENDDO
ZNUM(1:(NFLEVG+1)*(NFLEVG+1))=_ZERO_
ZDEN=0._JPRB
DO JGLG=IGLN,IGLX
  ZNUM(1:(NFLEVG+1)*(NFLEVG+1))=ZNUM(1:(NFLEVG+1)*(NFLEVG+1))&
   &+ZW(JGLG)*RFOAC(1:(NFLEVG+1)*(NFLEVG+1),0,JGLG)
  ZDEN=ZDEN+ZW(JGLG)
ENDDO

! * reset the zero zonal wavenumber coefficient to the average:
DO JGLG=IGLN,IGLX
  RFOAC(1:(NFLEVG+1)*(NFLEVG+1),0,JGLG)=ZNUM(1:(NFLEVG+1)*(NFLEVG+1))/ZDEN
ENDDO

! ------------------------------------------------------------------

! 5/ Closes file:

CALL LFIFER(IRP,NTCSR,'UNKNOWN')

! ------------------------------------------------------------------

! 6/ Statistics:

LLFOUTCNORM=LRFOUTCNORM(1).OR.LRFOUTCNORM(2).OR. &
 &LRFOUTCNORM(3).OR.LRFOUTCNORM(4)

IF (LLFOUTCNORM) THEN

! * clear-sky parallel/diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAB3C',RFORAB3C(1,0,IGLN))

! * clear-sky diffuse transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAB4C',RFORAB4C(1,0,IGLN))

! * clear-sky diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAB6C',RFORAB6C(1,0,IGLN))

! * cloudy parallel/diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAB3N',RFORAB3N(1,0,IGLN))

! * cloudy diffuse transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAB4N',RFORAB4N(1,0,IGLN))

! * cloudy diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAB6N',RFORAB6N(1,0,IGLN))

! * clear-sky parallel transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT1C',RFORAT1C(1,0,IGLN))

! * clear-sky parallel/diffuse transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT2C',RFORAT2C(1,0,IGLN))

! * clear-sky parallel/diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT3C',RFORAT3C(1,0,IGLN))

! * clear-sky diffuse transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT4C',RFORAT4C(1,0,IGLN))

! * clear-sky diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT5C',RFORAT5C(1,0,IGLN))

! * cloudy parallel transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT1N',RFORAT1N(1,0,IGLN))

! * cloudy parallel/diffuse transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT2N',RFORAT2N(1,0,IGLN))

! * cloudy parallel/diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT3N',RFORAT3N(1,0,IGLN))

! * cloudy diffuse transmissivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT4N',RFORAT4N(1,0,IGLN))

! * cloudy diffuse reflectivity.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'RAT5N',RFORAT5N(1,0,IGLN))

! * correction for cloudiness for thermal radiation.
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,'COR  ',RFOCOR(1,0,IGLN))

! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,IFLEVG,IGLX-IGLN+1,NTCMAX,'AC   ',RFOAC(1,0,IGLN))

ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPECTCFOUSM
