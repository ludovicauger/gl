SUBROUTINE WRTCFOU(YDGEOMETRY)

!**** *WRTCFOU*   - WRITES FOURIER COEFFICIENTS OF TRANSMISSION COEFFICIENTS
!                   ON A LFI FILE. DISTRIBUTED MEMORY CODE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *WRTCFOU(.....)*

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls some LFI routines.
!       Calls DIWRFOU.
!       Calls FOUTCNORM.

!     Reference.
!     ----------

!     Author.
!     -------
!      K. YESSAD (CNRM/GMAP). 
!      Original : FEB 1999

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Feb 2010): use YM_RADTC and RFORADTC
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LRFOUTCNORM, LRPLANE 
USE MODULE_RADTC_MIX, ONLY : YM_RADTC, RFORADTC, RFOAC
USE YOMLUN   , ONLY : NTCSR, NULOUT
USE YOMMP0   , ONLY : MYPROC, MYSETA, NGPSET2PE
USE YOMTAG   , ONLY : MTAGDISTFO

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IDGLG,IDIMG,IDIML,IFLEVG,IFACTFOUTC
INTEGER(KIND=JPIM) :: IFRSTLAT,IGLN,IGLX,IIOPROC,ILEN,ILENAC,ILSTLAT
INTEGER(KIND=JPIM) :: INAR,INARFIELDS,INARFRAME,INARI
INTEGER(KIND=JPIM) :: INDGLL,INIMES
INTEGER(KIND=JPIM) :: INUMF,IREP,IRP
INTEGER(KIND=JPIM) :: JF

LOGICAL :: LLFOUTCNORM,LLIMST,LLIOPROC

REAL(KIND=JPRB) :: ZFORADTCG(YDGEOMETRY%YRDIMV%NFLEVG,0:2*YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NDGLG,YM_RADTC%NDIM)
REAL(KIND=JPRB) :: ZFOACG((YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & 0:2*YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZFOTC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & 0:2*YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "diwrfou.intfb.h"
#include "foutcnorm.intfb.h"

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRTCFOU',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGUNG=>YDDIM%NDGUNG, NDGUXG=>YDDIM%NDGUXG, &
 & NTCMAX=>YDDIM%NTCMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NFRSTLAT=>YDMP%NFRSTLAT, NLSTLAT=>YDMP%NLSTLAT)
! ------------------------------------------------------------------

! 1/ Preliminary initialisations:

IRP=0
INARI=0
IF (LRPLANE) THEN
  INARFRAME=5
ELSE
  INARFRAME=3
ENDIF
INARFIELDS=1+YM_RADTC%NDIM
INAR=INARFRAME+INARFIELDS
IFACTFOUTC=1
LLIMST=.FALSE.
INIMES=1
IIOPROC=NGPSET2PE(1,1)
LLIOPROC=(IIOPROC == MYPROC)
ILSTLAT=MIN(NLSTLAT(MYSETA),NDGUXG)
IFRSTLAT=MAX(NFRSTLAT(MYSETA),NDGUNG)
INDGLL=ILSTLAT+1-IFRSTLAT   
IDIML=(YM_RADTC%NDIM*NFLEVG+(NFLEVG+1)*(NFLEVG+1))*(2*NTCMAX+1)*INDGLL
IDIMG=(YM_RADTC%NDIM*NFLEVG+(NFLEVG+1)*(NFLEVG+1))*(2*NTCMAX+1)*NDGLG

! ------------------------------------------------------------------

! 2/ Opens file:

IF (LLIOPROC) THEN
  CALL LFIAFM(IRP,NTCSR,IFACTFOUTC)
  CALL LFIOUV(IRP,NTCSR,.TRUE.,'FOUTC','NEW',.TRUE.,LLIMST,INIMES,INAR,INARI)
ENDIF

! ------------------------------------------------------------------

! 3/ Writes frame:

IF (LLIOPROC) THEN
  CALL LFIINTECR(IRP,NTCSR,'NTCMAX',NTCMAX,1)
  CALL LFIINTECR(IRP,NTCSR,'NDGLG',NDGLG,1)
  CALL LFIINTECR(IRP,NTCSR,'NFLEVG',NFLEVG,1)
  IF (LRPLANE) THEN
    CALL LFIINTECR(IRP,NTCSR,'NDGUNG',NDGUNG,1)
    CALL LFIINTECR(IRP,NTCSR,'NDGUXG',NDGUXG,1)
  ENDIF
ENDIF

! ------------------------------------------------------------------

! 4/ Memory transfer before processor communications:

INUMF=0
ZFOTC=0.0_JPRB

! * Radiation transmission coefficients other than Curtis matrix.
DO JF=1,YM_RADTC%NDIM
  ZFOTC(INUMF+1:INUMF+NFLEVG,0:2*NTCMAX,1:INDGLL)=&
   & RFORADTC(1:NFLEVG,0:2*NTCMAX,JF,1:INDGLL)
  INUMF=INUMF+NFLEVG
ENDDO

! * Curtis matrix for thermal radiation for clear sky.
IFLEVG=(NFLEVG+1)*(NFLEVG+1)
ZFOTC(INUMF+1:INUMF+IFLEVG,0:2*NTCMAX,1:INDGLL)=&
 & RFOAC(1:IFLEVG,0:2*NTCMAX,1:INDGLL)  
INUMF=INUMF+(NFLEVG+1)*(NFLEVG+1)

! ------------------------------------------------------------------

! 5/ Processor communications:

! * All procs other than IIOPROC send data towards IIOPROC.
CALL DIWRFOU(YDGEOMETRY,NTCMAX,INDGLL,NDGLG,NDGLG,INUMF,0,MTAGDISTFO,0,IIOPROC,IDIML,ZFOTC)

! * Proc IIOPROC receives data from the other procs.
IF (LLIOPROC) THEN
  IF (LRPLANE) THEN
    IDGLG=(NDGUXG-NDGUNG+1) 
  ELSE
    IDGLG=NDGLG
  ENDIF
  CALL DIWRFOU(YDGEOMETRY,NTCMAX,INDGLL,IDGLG,NDGLG,INUMF,1,&
   & MTAGDISTFO,0,IIOPROC,IDIMG,ZFOTC)  
ENDIF

! ------------------------------------------------------------------

! 6/ Memory transfer after processor communications:

IF (LLIOPROC) THEN

  INUMF=0

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    ZFORADTCG(1:NFLEVG,0:2*NTCMAX,1:NDGLG,JF)=&
     & ZFOTC(INUMF+1:INUMF+NFLEVG,0:2*NTCMAX,1:NDGLG)
    INUMF=INUMF+NFLEVG
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  ZFOACG(1:IFLEVG,0:2*NTCMAX,1:NDGLG)=&
   & ZFOTC(INUMF+1:INUMF+IFLEVG,0:2*NTCMAX,1:NDGLG)  
  INUMF=INUMF+(NFLEVG+1)*(NFLEVG+1)

ENDIF

! ------------------------------------------------------------------

! 7/ Writes fields:

IF (LLIOPROC) THEN

  IGLN=MAX(1,NDGUNG)
  IGLX=MIN(NDGLG,NDGUXG)
  ILEN=(IGLX-IGLN+1)*(1+2*NTCMAX)*NFLEVG
  ILENAC=(IGLX-IGLN+1)*(1+2*NTCMAX)*(NFLEVG+1)*(NFLEVG+1)
  IREP=0

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    CALL LFIECR(IREP,NTCSR,YM_RADTC%CLNAME(JF),ZFORADTCG(1,0,IGLN,JF),ILEN)
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  CALL LFIECR(IREP,NTCSR,'AC',ZFOACG(1,0,IGLN),ILENAC)

ENDIF

! ------------------------------------------------------------------

! 8/ Closes file:

IF (LLIOPROC) CALL LFIFER(IRP,NTCSR,'KEEP')

! ------------------------------------------------------------------

! 9/ Statistics:

LLFOUTCNORM=LRFOUTCNORM(1).OR.LRFOUTCNORM(2).OR.&
 & LRFOUTCNORM(3).OR.LRFOUTCNORM(4)  

IF (LLIOPROC.AND.LLFOUTCNORM) THEN

  IGLN=MAX(1,NDGUNG)
  IGLX=MIN(NDGLG,NDGUXG)

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    CALL FOUTCNORM(LRFOUTCNORM,NULOUT,NFLEVG,IGLX-IGLN+1,NTCMAX,&
     & YM_RADTC%CLNAME(JF),ZFORADTCG(1,0,IGLN,JF))
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  CALL FOUTCNORM(LRFOUTCNORM,NULOUT,IFLEVG,IGLX-IGLN+1,NTCMAX,&
   & 'AC   ',ZFOACG(1,0,IGLN))

ENDIF

! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRTCFOU',1,ZHOOK_HANDLE)
END SUBROUTINE WRTCFOU
