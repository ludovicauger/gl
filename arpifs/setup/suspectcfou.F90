SUBROUTINE SUSPECTCFOU(YDGEOMETRY)

!**** *SUSPECTCFOU* - READS FOURIER COEFFICIENTS OF TRANSMISSION COEFFICIENTS
!                     ON A LFI FILE. DISTRIBUTED MEMORY CODE.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUSPECTCFOU(.....)*

!        Explicit arguments :
!        --------------------
!        none

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!       Calls some LFI routines.
!       Calls DISFOU.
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
!      K.Yessad (Nov 2010): bugfix for ZW (LAM geometry).
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LRFOUTCNORM, LELAM
USE MODULE_RADTC_MIX, ONLY : YM_RADTC ,RFORADTC ,RFOAC
USE YOMLUN   , ONLY : NTCSR, NULOUT
USE YOMMP0   , ONLY : MYPROC, MY_REGION_NS, NGPSET2PE
USE YOMTAG   , ONLY : MTAGDISTFO
USE YOMLEG   , ONLY : YRCSGLEG

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IDIMG,IDIML,IFLEVG
INTEGER(KIND=JPIM) :: IERR,IFRSTLAT,IGLN,IGLX,IIOPROC,ILEN,ILENAC,ILSTLAT
INTEGER(KIND=JPIM) :: INAR,INARFIELDS,INARFRAME,INARI
INTEGER(KIND=JPIM) :: INDGLG,INDGLL,INDGUNG,INDGUXG,INFLEVG,INIMES,INTCMAX
INTEGER(KIND=JPIM) :: INUMF0,INUMF,IREP,IRP
INTEGER(KIND=JPIM) :: JGLG,JF

LOGICAL :: LLFOUTCNORM,LLIMST,LLIOPROC

REAL(KIND=JPRB) :: ZDEN
REAL(KIND=JPRB) :: ZFORADTCG(YDGEOMETRY%YRDIMV%NFLEVG,0:2*YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NDGLG,YM_RADTC%NDIM)
REAL(KIND=JPRB) :: ZFOACG((YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & 0:2*YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZFOTC(YM_RADTC%NDIM*YDGEOMETRY%YRDIMV%NFLEVG+(YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1),&
 & 0:2*YDGEOMETRY%YRDIM%NTCMAX,YDGEOMETRY%YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZNUM((YDGEOMETRY%YRDIMV%NFLEVG+1)*(YDGEOMETRY%YRDIMV%NFLEVG+1))
REAL(KIND=JPRB) :: ZW(YDGEOMETRY%YRDIM%NDGLG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "disfou.intfb.h"
#include "foutcnorm.intfb.h"

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPECTCFOU',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGUNG=>YDDIM%NDGUNG, NDGUXG=>YDDIM%NDGUXG, &
 & NTCMAX=>YDDIM%NTCMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & RC2M1=>YDGEM%RC2M1, RC2P1=>YDGEM%RC2P1, RSTRET=>YDGEM%RSTRET, &
 & NFRSTLAT=>YDMP%NFRSTLAT, NLSTLAT=>YDMP%NLSTLAT)
! ------------------------------------------------------------------

! 1/ Preliminary initialisations:

IRP=0
INARI=0
IF (LELAM) THEN
  INARFRAME=5
ELSE
  INARFRAME=3
ENDIF
INARFIELDS=1+YM_RADTC%NDIM
INAR=INARFRAME+INARFIELDS
LLIMST=.FALSE.
INIMES=1
IIOPROC=NGPSET2PE(1,1)
LLIOPROC=(IIOPROC == MYPROC)
IFRSTLAT=MAX(NDGUNG,NFRSTLAT(MY_REGION_NS))
ILSTLAT=MIN(NDGUXG,NLSTLAT(MY_REGION_NS))
INDGLL=ILSTLAT+1-IFRSTLAT
IDIML=(YM_RADTC%NDIM*NFLEVG+(NFLEVG+1)*(NFLEVG+1))*(2*NTCMAX+1)*INDGLL
IDIMG=(YM_RADTC%NDIM*NFLEVG+(NFLEVG+1)*(NFLEVG+1))*(2*NTCMAX+1)*NDGLG
INUMF0=(YM_RADTC%NDIM*NFLEVG+(NFLEVG+1)*(NFLEVG+1))

! ------------------------------------------------------------------

! 2/ Opens file:

IF (LLIOPROC) THEN
  CALL LFIOUV(IRP,NTCSR,.TRUE.,'FOUTC','UNKNOWN',.TRUE.,LLIMST,&
   & INIMES,INAR,INARI)  
ENDIF

! ------------------------------------------------------------------

! 3/ Reads frame and compare to model variables:

IF (LLIOPROC) THEN

  CALL LFIINTLEC(IRP,NTCSR,'NTCMAX',INTCMAX,1)
  CALL LFIINTLEC(IRP,NTCSR,'NDGLG',INDGLG,1)
  CALL LFIINTLEC(IRP,NTCSR,'NFLEVG',INFLEVG,1)
  IF (LELAM) THEN
    CALL LFIINTLEC(IRP,NTCSR,'NDGUNG',INDGUNG,1)
    CALL LFIINTLEC(IRP,NTCSR,'NDGUXG',INDGUXG,1)
  ENDIF

  IERR=0
  IF (INTCMAX /= NTCMAX) THEN
    WRITE (NULOUT,'(A,I4,A,I4,A)')&
     & ' INCONSISTENCY BETWEEN TRUNCATION READ ON FILE (=',&
     & INTCMAX,') AND NTCMAX (=',NTCMAX,').'  
    IERR=IERR+1
  ENDIF
  IF (INDGLG /= NDGLG) THEN
    WRITE (NULOUT,'(A,I4,A,I4,A)')&
     & ' INCONSISTENCY BETWEEN NUMBER OF LATITUDES READ ON FILE (=',&
     & INDGLG,') AND NDGLG (=',NDGLG,').'  
    IERR=IERR+1
  ENDIF
  IF (INFLEVG /= NFLEVG) THEN
    WRITE (NULOUT,'(A,I4,A,I4,A)')&
     & ' INCONSISTENCY BETWEEN NUMBER OF LAYERS READ ON FILE (=',&
     & INFLEVG,') AND NFLEVG (=',NFLEVG,').'  
    IERR=IERR+1
  ENDIF
  IF (LELAM) THEN
    IF (INDGUNG /= NDGUNG) THEN
      WRITE (NULOUT,'(A,I4,A,I4,A)')&
       & ' INCONSISTENCY BETWEEN INDGUNG  (=',&
       & INDGUNG,') AND NDGUNG (=',NDGUNG,').'  
      IERR=IERR+1
    ENDIF
    IF (INDGUXG /= NDGUXG) THEN
      WRITE (NULOUT,'(A,I4,A,I4,A)')&
       & ' INCONSISTENCY BETWEEN INDGUXG  (=',&
       & INDGUXG,') AND NDGUXG (=',NDGUXG,').'  
      IERR=IERR+1
    ENDIF
  ENDIF
  IF (IERR > 0) THEN
    CALL ABOR1(' SUSPECTCFOU: ABOR1 CALLED')
  ENDIF

ENDIF

! ------------------------------------------------------------------

! 4/ Reads fields:

IF (LLIOPROC) THEN
  IGLN=MAX(1,NDGUNG)
  IGLX=MIN(NDGLG,NDGUXG)
  ILEN=(IGLX-IGLN+1)*(1+2*NTCMAX)*NFLEVG
  ILENAC=(IGLX-IGLN+1)*(1+2*NTCMAX)*(NFLEVG+1)*(NFLEVG+1)
  IREP=0

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    CALL LFILEC(IREP,NTCSR,YM_RADTC%CLNAME(JF),ZFORADTCG(1,0,IGLN,JF),ILEN)
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  CALL LFILEC(IREP,NTCSR,'AC',ZFOACG(1,0,IGLN),ILENAC)

ENDIF

! ------------------------------------------------------------------

! 4bis/ Particuliar treatment for the Curtis matrix:

! * The file which provides the Curtis matrix can contain a horizontally
!   variable one. Since the new simplified physics now uses a horizontally
!   constant one, one has to compute the horizontal average of this field and
!   reset ZFOACG with this constant field; in practical that means that:
!   - all the non-zero zonal wavenumbers of ZFOACG will be reset to zero.
!   - all the zero zonal wavenumbers of ZFOACG will be reset with a constant
!     equal to the horizontal average.
!   - the weights used to compute the average are consistent with the
!     ones used in the physics (Gaussian weights + mapping factor).

IF (LLIOPROC) THEN

! * reset the non-zero zonal wavenumbers coefficients to zero:
  ZFOACG(1:(NFLEVG+1)*(NFLEVG+1),1:2*NTCMAX,1:NDGLG)=0.0_JPRB

! * computes the average:
  IF (LELAM) THEN
    ! horizontal variations of the mapping factor are neglected.
    ZW(IGLN:IGLX)=1.0_JPRB
  ELSE
    DO JGLG=IGLN,IGLX
      ZW(JGLG)=4._JPRB*RSTRET*RSTRET*YRCSGLEG%RW(JGLG)&
       & /((RC2P1+YRCSGLEG%RMU(JGLG)*RC2M1)*(RC2P1+YRCSGLEG%RMU(JGLG)*RC2M1))  
    ENDDO
  ENDIF
  ZNUM(1:(NFLEVG+1)*(NFLEVG+1))=0.0_JPRB
  ZDEN=0._JPRB
  DO JGLG=IGLN,IGLX
    ZNUM(1:(NFLEVG+1)*(NFLEVG+1))=ZNUM(1:(NFLEVG+1)*(NFLEVG+1))&
     & +ZW(JGLG)*ZFOACG(1:(NFLEVG+1)*(NFLEVG+1),0,JGLG)  
    ZDEN=ZDEN+ZW(JGLG)
  ENDDO

! * reset the zero zonal wavenumber coefficient to the average:
  DO JGLG=IGLN,IGLX
    ZFOACG(1:(NFLEVG+1)*(NFLEVG+1),0,JGLG)=ZNUM(1:(NFLEVG+1)*(NFLEVG+1))/ZDEN
  ENDDO

ENDIF

! ------------------------------------------------------------------

! 5/ Memory transfer before processor communications:

IF (LLIOPROC) THEN

  INUMF=0
  ZFOTC=0.0_JPRB

  ! * Radiation transmission coefficients other than Curtis matrix.
  DO JF=1,YM_RADTC%NDIM
    ZFOTC(INUMF+1:INUMF+NFLEVG,0:2*NTCMAX,IGLN:IGLX)=&
     & ZFORADTCG(1:NFLEVG,0:2*NTCMAX,IGLN:IGLX,JF)
    INUMF=INUMF+NFLEVG
  ENDDO

  ! * Curtis matrix for thermal radiation for clear sky.
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  ZFOTC(INUMF+1:INUMF+IFLEVG,0:2*NTCMAX,IGLN:IGLX)=&
   & ZFOACG(1:IFLEVG,0:2*NTCMAX,IGLN:IGLX)  
  INUMF=INUMF+(NFLEVG+1)*(NFLEVG+1)

ENDIF

! ------------------------------------------------------------------

! 6/ Processor communications:

! * Proc IIOPROC sends data towards the other procs.
IF (LLIOPROC) THEN
  CALL DISFOU(YDGEOMETRY,NTCMAX,INDGLL,NDGLG,NDGLG,INUMF0,0,&
   & MTAGDISTFO,0,IIOPROC,IDIMG,ZFOTC)  
ENDIF

! * All procs other than IIOPROC receive data from IIOPROC.
IF (.NOT.LLIOPROC) THEN
  CALL DISFOU(YDGEOMETRY,NTCMAX,INDGLL,NDGLG,NDGLG,INUMF0,1,&
   & MTAGDISTFO,0,IIOPROC,IDIML,ZFOTC)  
ENDIF

! ------------------------------------------------------------------

! 7/ Memory transfer after processor communications:

INUMF=0

! * Radiation transmission coefficients other than Curtis matrix.
DO JF=1,YM_RADTC%NDIM
  RFORADTC(1:NFLEVG,0:2*NTCMAX,JF,1:INDGLL)=&
   & ZFOTC(INUMF+1:INUMF+NFLEVG,0:2*NTCMAX,1:INDGLL)  
  INUMF=INUMF+NFLEVG
ENDDO

! * Curtis matrix for thermal radiation for clear sky.
IFLEVG=(NFLEVG+1)*(NFLEVG+1)
RFOAC(1:IFLEVG,0:2*NTCMAX,1:INDGLL)=&
 & ZFOTC(INUMF+1:INUMF+IFLEVG,0:2*NTCMAX,1:INDGLL)  
INUMF=INUMF+(NFLEVG+1)*(NFLEVG+1)

! ------------------------------------------------------------------

! 8/ Closes file:

IF (LLIOPROC) CALL LFIFER(IRP,NTCSR,'UNKNOWN')

! ------------------------------------------------------------------

! 9/ Statistics:

LLFOUTCNORM=LRFOUTCNORM(1).OR.LRFOUTCNORM(2).OR.&
 & LRFOUTCNORM(3).OR.LRFOUTCNORM(4)  

IF (LLIOPROC.AND.LLFOUTCNORM) THEN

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
IF (LHOOK) CALL DR_HOOK('SUSPECTCFOU',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPECTCFOU
