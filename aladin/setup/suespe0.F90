SUBROUTINE SUESPE0

!**** *SUESPE0*  - Initialize the spectral mean to 0. for ALADIN

!     Purpose.
!     --------
!           Initialize the spectral mean fields to 0.

!**   Interface.
!     ----------
!        *CALL* *SUESPE0*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        The spectral mean fo the winds for ALADIN.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation about TL and AD for ALADIN

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT (based on SUSPE0)

!     Modifications.
!     --------------
!        Original : 95-07-25
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!      -----------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMSP    , ONLY : SPA1

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JLEV, JVAR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------------

!*       1.    Initialize spectral mean fields
!              --------------------------------

IF (LHOOK) CALL DR_HOOK('SUESPE0',0,ZHOOK_HANDLE)
DO JVAR=1,2
  DO JLEV=1,NFLEVG
    SPA1(JLEV,JVAR)=0.0_JPRB
  ENDDO
ENDDO

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUESPE0',1,ZHOOK_HANDLE)
END SUBROUTINE SUESPE0
