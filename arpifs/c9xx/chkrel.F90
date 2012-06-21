SUBROUTINE CHKREL(KSTEP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX
USE YOMLAP   , ONLY : NASN0
USE PTRSPOR  , ONLY : XRNM     ,XENM     ,XDIA
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *CHKREL*

!     PURPOSE.
!     --------
!     This routine computes the relative deviation to mean orography.

!**   INTERFACE.
!     ----------
!     CALL CHKREL(KSTEP)
!       KSTEP=1 distance between initial and mean orography
!       KSTEP=2 distance between  final  and mean orography, ratio

!     METHOD.
!     -------

!     AUTHORS.
!     --------
!      D. Giard 99-07-21 from the study of P. Marguinaud and Y. Moudden

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM) :: JM ,JN
REAL(KIND=JPRB) :: ZSUM, ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHKREL',0,ZHOOK_HANDLE)
ZEPS=1.E-12_JPRB

IF (KSTEP == 1) THEN

  DO JN=0,NSMAX
    ZSUM=0.0_JPRB 
    DO JM=-JN,JN
      ZSUM=ZSUM + (XRNM(NASN0(JN)+JM)-XENM(NASN0(JN)+JM))**2
    ENDDO
    XDIA(JN)=SQRT(ZSUM)
  ENDDO

ELSEIF (KSTEP == 2) THEN

  DO JN=0,NSMAX
    ZSUM=0.0_JPRB 
    DO JM=-JN,JN
      ZSUM=ZSUM + (XRNM(NASN0(JN)+JM)-XENM(NASN0(JN)+JM))**2
    ENDDO
    XDIA(JN)=SQRT(ZSUM)/MAX(XDIA(JN),ZEPS)
  ENDDO

  WRITE(NULOUT,'('' RELATIVE DEVIATION TO MEAN OROGRAPHY'',&
   & ''  AS A FUNCTION OF TOTAL WAVENUMBER'',/,&
   & '' (N,D=(Rf-Rm)/(Ri-Rm))'')')  
  WRITE(NULOUT,'(I6,F12.2)') (JN,XDIA(JN),JN=0,NSMAX)

ENDIF

IF (LHOOK) CALL DR_HOOK('CHKREL',1,ZHOOK_HANDLE)
END SUBROUTINE CHKREL

