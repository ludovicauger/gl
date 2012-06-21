SUBROUTINE SPTRLCZ(YD_PVIN,KWTRMIN,KWTRMAX)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMGRB, ONLY: NGRBSP2, NGRBSP3
USE YOMLAP, ONLY: MYMS
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

!     Purpose.
!     --------
!       Truncate a spectral state vector.
!       SPTRLCZ replaces SPTRLCZTL and SPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original : 02-08-02
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(CONTROL_VECTOR)               :: YD_PVIN ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KWTRMIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWTRMAX 
TYPE(spectral_field) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: jf, jm, im, js, I_LEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPTRLCZ',0,ZHOOK_HANDLE)
CALL allocate_spec(YL_ZSPEC,YD_PVIN%nsmax,YD_PVIN%nmsmax,YD_PVIN%ns3d,YD_PVIN%ns2d,YD_PVIN%ns1d,NGRBSP3,NGRBSP2)
YL_ZSPEC=YD_PVIN%initcv(:)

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

DO jf=1,YL_ZSPEC%ns3d
  DO jm=1,YL_ZSPEC%nump
    im=MYMS(jm)
    IF (im<KWTRMIN .OR. im>KWTRMAX) THEN
      I_LEN=2*(YL_ZSPEC%nsmax-im+1)-1
      js=YL_ZSPEC%nasm0(im)
      YL_ZSPEC%sp3d(:,js:js+I_LEN,jf) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO jf=1,YL_ZSPEC%ns2d
  DO jm=1,YL_ZSPEC%nump
    im=MYMS(jm)
    IF (im>=KWTRMIN .AND. im<=KWTRMAX) THEN
      I_LEN=2*(YL_ZSPEC%nsmax-im+1)-1
      js=YL_ZSPEC%nasm0(im)
      YL_ZSPEC%sp2d(js:js+I_LEN,jf)= 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

YD_PVIN%initcv(:)=YL_ZSPEC
CALL DEALLOCATE_SPEC(YL_ZSPEC)

IF (LHOOK) CALL DR_HOOK('SPTRLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE SPTRLCZ
