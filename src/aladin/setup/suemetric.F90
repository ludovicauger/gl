SUBROUTINE SUEMETRIC(KSMAX,PMET,PMETDER,PMETKE)

!**** *SUEMETRIC* - Compute metric for spectral norms computation - Aladin.

!     Purpose.
!     --------
!        To compute the metric used for spectral norms computation,
!        and to initialise the zonal truncation. - ALADIN.

!**   Interface.
!     ----------
!        *CALL* *SUEMETRIC(KINDPP)

!        Explicit arguments :
!        --------------------
!          KSMAX   : zonal truncation
!          PMET    : metric for basic fields
!          PMETDER : metric for derivatives
!          PMETKE  : metric for kinetic energy

!        Implicit arguments :  See modules above
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------
!        Original : 99-02-08 from SPNORMSM
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NMSMAX   ,NSPECG
USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM  ,NPME
USE YEMDIM   , ONLY : NISNAX

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSMAX 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMET(NSPECG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMETDER(NSPECG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMETKE(NSPECG) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISPE, JM, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEMETRIC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    ZONAL TRUNCATION
!              ----------------

KSMAX=NMSMAX

!*       2.    METRIC
!              ------

DO JM=0,NMSMAX
  DO JN=0, NISNAX(JM)
    ISPE=NPME(JM)+JN
    PMET   (ISPE)=1.0_JPRB
    PMETDER(ISPE)=-RLEPDIM(ISPE)
    PMETKE (ISPE)=-RLEPINM(ISPE)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEMETRIC',1,ZHOOK_HANDLE)
END SUBROUTINE SUEMETRIC
