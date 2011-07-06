SUBROUTINE INFLCALC

!**** *INFLCALC*

!     Purpose.
!     --------
!        Computes inflation factor 

!**   Interface.
!     ----------
!        *CALL* *INFLCALC

!        Explicit arguments :     none
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See (Raynaud et al., QJRMS 2010)

!     Externals.
!     ----------
!      see includes below

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Loik Berre.
!        Original    : nov 2010

!     Modifications.
!     --------------
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG
USE YOMDYN   , ONLY : SITLAF
USE YOMLUN   , ONLY : NULOUT

!     -------------------------------------------------------------------------

IMPLICIT NONE
 
REAL(KIND=JPRB) :: ZINFL(5*NFLEVG+1), ZINFL_GLOB(5)

INTEGER(KIND=JPIM) :: JVAR, JVAR_HSTRATO
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZFCEREF(5*NFLEVG+1), ZFCEENS(5*NFLEVG+1)

CHARACTER(LEN=30) ::  clfile

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INFLCALC',0,ZHOOK_HANDLE)
!     -------------------------------------------------------------------------

!        1. Read average "ensemble" std-devs

clfile='std_eb_profile_bgevecs'
OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED')
! std-dev of VOR
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEENS(JVAR)
ENDDO
! std-dev of T
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEENS(  NFLEVG+JVAR)
ENDDO
! std-dev of SP
READ(60,*)
READ(60,*)   ZFCEENS(2*NFLEVG+1)
! std-dev of Q
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEENS(2*NFLEVG+1+JVAR)
ENDDO
! std-dev of U
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEENS(3*NFLEVG+1+JVAR)
ENDDO
! std-dev of V
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEENS(4*NFLEVG+1+JVAR)
ENDDO
CLOSE(60)

!        2. Read average "reference" std-devs

clfile='std_eb_profile_bgvecs'
OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED')
! std-dev of VOR
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEREF(JVAR)
ENDDO
! std-dev of T
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEREF(  NFLEVG+JVAR)
ENDDO
! std-dev of SP
READ(60,*)
READ(60,*)   ZFCEREF(2*NFLEVG+1)
! std-dev of Q
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEREF(2*NFLEVG+1+JVAR)
ENDDO
! std-dev of U
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEREF(3*NFLEVG+1+JVAR)
ENDDO
! std-dev of V
READ(60,*)
DO JVAR=1,NFLEVG
  READ(60,*) ZFCEREF(4*NFLEVG+1+JVAR)
ENDDO
CLOSE(60)
 
!        3. Calculate and write average std-dev ratios

DO JVAR=1,5*NFLEVG+1
  ZINFL(JVAR)=ZFCEREF(JVAR)/ZFCEENS(JVAR)
ENDDO

! calculate a 3-level vertical average for T and U inflation profiles
! for vertical levels between 2 and NFLEVG-1
!
! for T
DO JVAR=2,NFLEVG-1
  ZINFL(NFLEVG+JVAR)=( ZINFL(NFLEVG+JVAR-1)+ZINFL(NFLEVG+JVAR) &
 &                   + ZINFL(NFLEVG+JVAR+1) )/3.
ENDDO
!
! for U
DO JVAR=2,NFLEVG-1
  ZINFL(3*NFLEVG+1+JVAR)=( ZINFL(3*NFLEVG+1+JVAR-1)+ZINFL(3*NFLEVG+1+JVAR) &
 &                       + ZINFL(3*NFLEVG+1+JVAR+1) )/3.
ENDDO

clfile='inflation_mean'
OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED')
!WRITE(60,*)'Ordre des facteurs : VO, T, PS, Q'

! std-dev ratio of VOR
ZINFL_GLOB(1)=SUM(ZINFL(1:NFLEVG))/NFLEVG
WRITE(60,*)'STD-DEV RATIO FOR VOR'
WRITE(60,*) ZINFL_GLOB(1)

! std-dev ratio of T
ZINFL_GLOB(2)=SUM(ZINFL(NFLEVG+1:2*NFLEVG))/NFLEVG
WRITE(60,*)'STD-DEV RATIO FOR T'
WRITE(60,*) ZINFL_GLOB(2)

! std-dev ratio of SP
ZINFL_GLOB(3)=ZINFL(2*NFLEVG+1)
WRITE(60,*)'STD-DEV RATIO FOR lnPs'
WRITE(60,*) ZINFL_GLOB(3)

! std-dev ratio of Q
ZINFL_GLOB(4)=SUM(ZFCEREF(2*NFLEVG+2:3*NFLEVG+1))/SUM(ZFCEENS(2*NFLEVG+2:3*NFLEVG+1))
WRITE(60,*)'STD-DEV RATIO FOR Q'
WRITE(60,*) ZINFL_GLOB(4)

! std-dev ratio of U and V
ZINFL_GLOB(5)=SUM(ZINFL(3*NFLEVG+2:5*NFLEVG+1))/(2.*NFLEVG)
WRITE(60,*)'STD-DEV RATIO FOR U AND V'
WRITE(60,*) ZINFL_GLOB(5)
 
! std-dev ratio of U for each vertical level above 100 hPa and
! std-dev ratio of T for each vertical level below 100 hPa
WRITE(60,*)'STD-DEV RATIO PROFILE FOR U IN HIGH STRATO AND FOR T BELOW'
DO JVAR=1,NFLEVG
  IF (SITLAF(JVAR)<10000._JPRB) JVAR_HSTRATO=JVAR
ENDDO
DO JVAR=1,JVAR_HSTRATO
  WRITE(60,*) ZINFL(3*NFLEVG+1+JVAR)
ENDDO
DO JVAR=JVAR_HSTRATO+1,NFLEVG
  WRITE(60,*) ZINFL(NFLEVG+JVAR)
ENDDO

! std-dev ratio of U for each vertical level
WRITE(60,*)'STD-DEV RATIO PROFILE FOR U '
DO JVAR=1,NFLEVG
  WRITE(60,*) ZINFL(3*NFLEVG+1+JVAR)
ENDDO

CLOSE(60)

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INFLCALC',1,ZHOOK_HANDLE)
END SUBROUTINE INFLCALC

