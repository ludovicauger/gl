SUBROUTINE WRTCFOUSM

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LRFOUTCNORM, LRPLANE 
USE YOMDIM   , ONLY : NTCMAX   ,NDGLG    ,NFLEVG   ,NDGUNG   ,&
           &NDGUXG
USE YOMFOUTC , ONLY : RFORAB3C ,RFORAB4C ,RFORAB6C ,RFORAB3N ,&
           &RFORAB4N ,RFORAB6N ,RFORAT1C ,RFORAT2C ,RFORAT3C ,&
           &RFORAT4C ,RFORAT5C ,RFORAT1N ,RFORAT2N ,RFORAT3N ,&
           &RFORAT4N ,RFORAT5N ,RFOCOR   ,RFOAC
USE YOMLUN   , ONLY : NTCSR    ,NULOUT

#ifdef DOC

!**** *WRTCFOUSM*   - WRITES FOURIER COEFFICIENTS OF TRANSMISSION COEFFICIENTS
!                     ON A LFI FILE. SHARED MEMORY CODE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *WRTCFOUSM(.....)*

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls some LFI routines.
!       Calls FOUTCNORM

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP). 

!     Modifications.
!     --------------
!        Original : FEB 1999
!        Modified by G> Radnoti 99/11/07  ALADIN geometry

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * LOCAL INTEGER:
INTEGER_M :: IFACTFOUTC
INTEGER_M :: IFLEVG
INTEGER_M :: IGLN
INTEGER_M :: IGLX
INTEGER_M :: ILEN
INTEGER_M :: ILENAC
INTEGER_M :: INAR
INTEGER_M :: INARFIELDS
INTEGER_M :: INARFRAME
INTEGER_M :: INARI
INTEGER_M :: INIMES
INTEGER_M :: IREP
INTEGER_M :: IRP

! * LOCAL LOGICAL:
LOGICAL :: LLFOUTCNORM
LOGICAL :: LLIMST

! ------------------------------------------------------------------

! 1/ Preliminary initialisations:

IRP=0
INARI=0
IF (LRPLANE) THEN
  INARFRAME=5
ELSE
  INARFRAME=3
ENDIF
INARFIELDS=18
INAR=INARFRAME+INARFIELDS
IFACTFOUTC=1
LLIMST=.FALSE.
INIMES=1

! ------------------------------------------------------------------

! 2/ Opens file:

CALL LFIAFM(IRP,NTCSR,IFACTFOUTC)
CALL LFIOUV(IRP,NTCSR,.TRUE.,'FOUTC','NEW',.TRUE.,LLIMST &
 &,INIMES,INAR,INARI)

! ------------------------------------------------------------------

! 3/ Writes frame:

CALL LFIINTECR(IRP,NTCSR,'NTCMAX',NTCMAX,1)
CALL LFIINTECR(IRP,NTCSR,'NDGLG',NDGLG,1)
CALL LFIINTECR(IRP,NTCSR,'NFLEVG',NFLEVG,1)
IF (LRPLANE) THEN
  CALL LFIINTECR(IRP,NTCSR,'NDGUNG',NDGUNG,1)
  CALL LFIINTECR(IRP,NTCSR,'NDGUXG',NDGUXG,1)
ENDIF
! ------------------------------------------------------------------

! 4/ Writes fields:

IGLN=MAX(1,NDGUNG)
IGLX=MIN(NDGLG,NDGUXG)
ILEN=(IGLX-IGLN+1)*(1+2*NTCMAX)*NFLEVG
ILENAC=(IGLX-IGLN+1)*(1+2*NTCMAX)*(NFLEVG+1)*(NFLEVG+1)
IREP=0

! * clear-sky parallel/diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAB3C',RFORAB3C(1,0,IGLN),ILEN)

! * clear-sky diffuse transmissivity.
CALL LFIECR(IREP,NTCSR,'RAB4C',RFORAB4C(1,0,IGLN),ILEN)

! * clear-sky diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAB6C',RFORAB6C(1,0,IGLN),ILEN)

! * cloudy parallel/diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAB3N',RFORAB3N(1,0,IGLN),ILEN)

! * cloudy diffuse transmissivity.
CALL LFIECR(IREP,NTCSR,'RAB4N',RFORAB4N(1,0,IGLN),ILEN)

! * cloudy diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAB6N',RFORAB6N(1,0,IGLN),ILEN)

! * clear-sky parallel transmissivity.
CALL LFIECR(IREP,NTCSR,'RAT1C',RFORAT1C(1,0,IGLN),ILEN)

! * clear-sky parallel/diffuse transmissivity.
CALL LFIECR(IREP,NTCSR,'RAT2C',RFORAT2C(1,0,IGLN),ILEN)

! * clear-sky parallel/diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAT3C',RFORAT3C(1,0,IGLN),ILEN)

! * clear-sky diffuse transmissivity.
CALL LFIECR(IREP,NTCSR,'RAT4C',RFORAT4C(1,0,IGLN),ILEN)

! * clear-sky diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAT5C',RFORAT5C(1,0,IGLN),ILEN)

! * cloudy parallel transmissivity.
CALL LFIECR(IREP,NTCSR,'RAT1N',RFORAT1N(1,0,IGLN),ILEN)

! * cloudy parallel/diffuse transmissivity.
CALL LFIECR(IREP,NTCSR,'RAT2N',RFORAT2N(1,0,IGLN),ILEN)

! * cloudy parallel/diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAT3N',RFORAT3N(1,0,IGLN),ILEN)

! * cloudy diffuse transmissivity.
CALL LFIECR(IREP,NTCSR,'RAT4N',RFORAT4N(1,0,IGLN),ILEN)

! * cloudy diffuse reflectivity.
CALL LFIECR(IREP,NTCSR,'RAT5N',RFORAT5N(1,0,IGLN),ILEN)

! * correction for cloudiness for thermal radiation.
CALL LFIECR(IREP,NTCSR,'COR',RFOCOR(1,0,IGLN),ILEN)

! * Curtis matrix for thermal radiation for clear sky.
CALL LFIECR(IREP,NTCSR,'AC',RFOAC(1,0,IGLN),ILENAC)

! ------------------------------------------------------------------

! 5/ Closes file:

CALL LFIFER(IRP,NTCSR,'KEEP')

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
END SUBROUTINE WRTCFOUSM
