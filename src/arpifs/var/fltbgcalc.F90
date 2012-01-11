SUBROUTINE FLTBGCALC

!*** *FLTBGCALC*
 
!   Purpose.
!   --------
!      To calculate a spectral filter to the standard deviations of
!      background error. This removes much of the random noise induced
!      by the finite size ensemble.

!   Interface.
!   ----------

!      CALL FLTBGCALC(...)

!   Explicit arguments : 
!   --------------------           

!   Reference.
!   ----------

!   Author.
!   -------
!      Laure Raynaud

!   Modifications.
!   --------------
!      Original   09-
!-----------------------------------------------------------------------
 
USE PARKIND1 , ONLY : JPIM,JPRB
USE YOMCT0B  , ONLY : LECMWF
USE YOMHOOK  , ONLY : LHOOK,DR_HOOK
USE YOMDIM   , ONLY : NFLEVL,NS3D
USE YOMJG    , ONLY : JB_STRUCT ! SPJB_VARS_INFO, N_SPJB_VARS, LOBJTRUNC
                                !,NSMAXT 
USE YOMMP    , ONLY : MYPROC

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: j,iend,istart,IPTJB,JFIELD,JLEV,JN,IOMASTER
INTEGER(KIND=JPIM) :: ITRUNCOBJ(NFLEVL)

REAL(KIND=JPRB), ALLOCATABLE :: ZFILT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPSE30(:),ZPS30(:),&
        & ZPSE3(:,:,:),ZPS3(:,:,:),&
        & ZPSNF3(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER(LEN=15) :: CLFILE_SIGNAL
 CHARACTER(LEN=15) :: CLFILE_NOISE
 CHARACTER(LEN=9)  :: CLFILE
 CHARACTER(LEN=2)  :: CLPARAM

#include "objtrunc.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FLTBGCALC',0,ZHOOK_HANDLE)

!_ Read power spectra of raw signal and sampling noise

IOMASTER=1

ALLOCATE (ZPSE30(NFLEVL*(JB_STRUCT%CONFIG%NSMAXT+2)))
ALLOCATE (ZPS30(NFLEVL*(JB_STRUCT%CONFIG%NSMAXT+2)))
ALLOCATE (ZPSE3(NFLEVL,0:JB_STRUCT%CONFIG%NSMAXT,NS3D))
ALLOCATE (ZPS3(NFLEVL,0:JB_STRUCT%CONFIG%NSMAXT,NS3D))

ZPSE30= 0.0_JPRB
ZPS30 = 0.0_JPRB
ZPS3  = 0.0_JPRB
ZPSE3 = 0.0_JPRB

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3 .OR. &
    & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN

    IF (JFIELD==1) THEN
      CLFILE_SIGNAL='power_signal_VO'
      CLFILE_NOISE ='power_noise_VO'
    ELSEIF (JFIELD==2) THEN
      CLFILE_SIGNAL='power_signal_D'
      CLFILE_NOISE ='power_noise_D'
    ELSEIF (JFIELD==3) THEN
      CLFILE_SIGNAL='power_signal_T'
      CLFILE_NOISE ='power_noise_T'
    ELSEIF (JFIELD==5) THEN
      CLFILE_SIGNAL='power_signal_Q'
      CLFILE_NOISE ='power_noise_Q'
    ENDIF

    ZPS30  = 0.0_JPRB
    ZPSE30 = 0.0_JPRB

    IF (MYPROC==IOMASTER .OR. .NOT.LECMWF) THEN
      OPEN(UNIT=60,FILE=TRIM(CLFILE_SIGNAL),FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
      DO j=1,NFLEVL*(JB_STRUCT%CONFIG%NSMAXT+2)
        READ(60,*)ZPS30(j)
      ENDDO
      CLOSE(60)
      OPEN(UNIT=60,FILE=TRIM(CLFILE_NOISE),FORM='FORMATTED',ACCESS='SEQUENTIAL',STATUS='OLD')
      DO j=1,NFLEVL*(JB_STRUCT%CONFIG%NSMAXT+2)
        READ(60,*)ZPSE30(j)
      ENDDO
      CLOSE(60)
    ENDIF

    iend=0
    DO JLEV=1,NFLEVL
      istart=iend+2
      iend=istart+JB_STRUCT%CONFIG%NSMAXT
      ZPS3(JLEV,0:JB_STRUCT%CONFIG%NSMAXT,IPTJB) = ZPS30(istart:iend) 
      ZPSE3(JLEV,0:JB_STRUCT%CONFIG%NSMAXT,IPTJB)= ZPSE30(istart:iend) 
    ENDDO

  ENDIF
ENDDO

DEALLOCATE (ZPS30)
DEALLOCATE (ZPSE30)

!_ Power spectra of noise-free signal are obtained by subtraction

ALLOCATE (ZPSNF3(NFLEVL,0:JB_STRUCT%CONFIG%NSMAXT,NS3D))
ZPSNF3 = 0.0_JPRB

ZPSNF3(:,:,:)=ZPS3(:,:,:)-ZPSE3(:,:,:)

DEALLOCATE (ZPS3)

!_ Calculate the spectral filter

ALLOCATE(ZFILT(0:JB_STRUCT%CONFIG%NSMAXT,NFLEVL))

 CLFILE='trunc_obj'
IF (MYPROC==IOMASTER) THEN
  OPEN(UNIT=60,FILE=CLFILE,FORM='FORMATTED')
ENDIF

DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ITRUNCOBJ=42_JPIM

  IF (JFIELD==1) THEN
    CLPARAM='VO'
  ELSEIF (JFIELD==2) THEN
    CLPARAM='D'
  ELSEIF (JFIELD==3) THEN
    CLPARAM='T'
  ELSEIF (JFIELD==5) THEN
    CLPARAM='Q' 
  ENDIF

  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA3 .OR. &
    & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL) THEN
    ZFILT=0.0_JPRB
    DO JLEV=1,NFLEVL   
      DO JN=0,JB_STRUCT%CONFIG%NSMAXT 
        IF (ZPSNF3(JLEV,JN,IPTJB)<0) THEN
          ZFILT(JN,JLEV)=0
        ELSE
          ZFILT(JN,JLEV)=1/(1+ZPSE3(JLEV,JN,IPTJB)/ZPSNF3(JLEV,JN,IPTJB))  
        ENDIF
      ENDDO 
    ENDDO
  ENDIF

  ! Calculate the appropriate truncation to fit the filter defined in fltbgerr 
  IF (JB_STRUCT%CONFIG%LOBJTRUNC) THEN
    CALL OBJTRUNC(ZFILT,ITRUNCOBJ)
  ENDIF

  IF (MYPROC==IOMASTER) THEN
    DO JLEV=1,NFLEVL 
      WRITE(60,*)TRIM(CLPARAM),ITRUNCOBJ(JLEV)
    ENDDO 
  ENDIF

ENDDO

IF (MYPROC==IOMASTER) THEN
  CLOSE(60)
ENDIF

DEALLOCATE (ZFILT)
DEALLOCATE (ZPSE3)
DEALLOCATE (ZPSNF3)

IF (LHOOK) CALL DR_HOOK('FLTBGCALC',1,ZHOOK_HANDLE)

END SUBROUTINE FLTBGCALC
