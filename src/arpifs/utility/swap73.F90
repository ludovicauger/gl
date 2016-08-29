SUBROUTINE SWAP73

!**** *SWAP73* - ROUTINE TO SWAP SP3 AND SP7 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP73*

!        IMPLICIT ARGUMENTS :  SP7Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY *ECMWF*  (based on SWAP53)
!      ORIGINAL : 91-11-22

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-04-30 Aladin only
!      B. Chapnik : 22-mar-06 phase w/ 30R2   
!      M. Jidane  : 05-04-2006 - CY31 Phasing
!      M. Fisher  : SPA7 no longer exists.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SWAP73',0,ZHOOK_HANDLE)
CALL ABOR1 ('SPA7 NO LONGER EXISTS.')
IF (LHOOK) CALL DR_HOOK('SWAP73',1,ZHOOK_HANDLE)

END SUBROUTINE SWAP73
