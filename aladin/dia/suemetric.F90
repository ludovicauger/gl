SUBROUTINE SUEMETRIC(KSMAX,PMET,PMETDER,PMETKE)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPECG
USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM  ,NPME

#ifdef DOC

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSMAX 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMET(NSPECG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMETDER(NSPECG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PMETKE(NSPECG) 
INTEGER(KIND=JPIM) :: ISMMAX(0:NSMAX),ISNMAX(0:NMSMAX)

INTEGER(KIND=JPIM) :: IN, ISPE, JM, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    ZONAL TRUNCATION
!              ----------------

IF (LHOOK) CALL DR_HOOK('SUEMETRIC',0,ZHOOK_HANDLE)
KSMAX=NMSMAX

!*       2.    METRIC
!              ------

CALL ELLIPS(NSMAX,NMSMAX,ISNMAX,ISMMAX)
DO JM=0,NMSMAX
  IN = ISNMAX(JM)
  DO JN=0,IN
    ISPE=NPME(JM)+JN
    PMET   (ISPE)=1.0_JPRB
    PMETDER(ISPE)=-RLEPDIM(ISPE)
    PMETKE (ISPE)=-RLEPINM(ISPE)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('SUEMETRIC',1,ZHOOK_HANDLE)
END SUBROUTINE SUEMETRIC
