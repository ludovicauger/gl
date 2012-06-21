SUBROUTINE SPEC_TRUNC(YD_SPEC,ksmin,ksmax)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0, ONLY: LELAM
USE YOMLAP, ONLY: MYMS
USE SPECTRAL_FIELDS

!     Purpose.
!     --------
!       Truncate a spectral field.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original : 02-08-02
!     C.Fischer   03-03-26 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YD_SPEC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM) :: jf, jm, im, js, I_LEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!     1. Determine mask that satisfy truncation criteria :
!        Truncate the state vector to spectral components with total
!        wave number n: KWTRMIN < n < KWTRMAX

!III=0
!DO JN=0,NSMAX
!  DO JM=-JN,JN
!    III=III+1
!    IF(JN < KWTRMIN.OR.JN > KWTRMAX) THEN
!      ZMASK(III)=_ZERO_
!    ELSE
!      ZMASK(III)=_ONE_
!    ENDIF
!  ENDDO
!ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC_TRUNC',0,ZHOOK_HANDLE)
IF (.NOT.LELAM) THEN
  DO jf=1,YD_SPEC%ns3d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      IF (im<ksmin .OR. im>ksmax) THEN
        I_LEN=2*(YD_SPEC%nsmax-im+1)-1
        js=YD_SPEC%nasm0(im)
        YD_SPEC%sp3d(:,js:js+I_LEN,jf) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO

  DO jf=1,YD_SPEC%ns2d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      IF (im>=ksmin .AND. im<=ksmax) THEN
        I_LEN=2*(YD_SPEC%nsmax-im+1)-1
        js=YD_SPEC%nasm0(im)
        YD_SPEC%sp2d(js:js+I_LEN,jf)= 0.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ELSE
  DO jf=1,YD_SPEC%ns3d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      I_LEN=4*ksmin-1
      js=YD_SPEC%nesm0(im)
      YD_SPEC%sp3d(:,js:js+I_LEN,jf) = 0.0_JPRB
      I_LEN=YD_SPEC%ncpl4m(im)-4*(ksmax+1)-1
      js=YD_SPEC%nesm0(im)+4*(ksmax+1)
      YD_SPEC%sp3d(:,js:js+I_LEN,jf) = 0.0_JPRB
    ENDDO
  ENDDO

  DO jf=1,YD_SPEC%ns2d
    DO jm=1,YD_SPEC%nump
      im=MYMS(jm)
      I_LEN=4*ksmin-1
      js=YD_SPEC%nesm0(im)
      YD_SPEC%sp2d(js:js+I_LEN,jf) = 0.0_JPRB
      I_LEN=YD_SPEC%ncpl4m(im)-4*(ksmax+1)-1
      js=YD_SPEC%nesm0(im)+4*(ksmax+1)
      YD_SPEC%sp2d(js:js+I_LEN,jf) = 0.0_JPRB
    ENDDO
  ENDDO

  IF (ksmin > 0) THEN
    DO jf=1,YD_SPEC%ns1d
      YD_SPEC%sp1d(:,jf) = 0.0_JPRB
    ENDDO
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SPEC_TRUNC',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC_TRUNC
