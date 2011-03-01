SUBROUTINE ESPNORMAVE(KLEVXG,PNORM,PMEAN,PAVE)

!**** *ESPNORMAVE* - Averages of norms in spectral space contribution of mean wind - Aladin

!     Purpose.
!     --------
!        To compute the contribution of mean wind to the kinetic energy, and add it to
!        the contribution of vorticity and divergence.
!        Computation for each level and for all levels

!**   Interface.
!     ----------
!        *CALL* *ESPNORMAVE(...)

!        Explicit arguments :
!        --------------------
!        KLEVXG  : number of levels to compute
!        PNORM   : Average Vor/Div contribution for each level
!        PMEAN   : Average mean wind contribution for each level
!        PAVE    : Average norm for all levels

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------
!      Called by SPNORMM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 99-02-08
!  Ryad El Khatib : 03-05-19 B-level distribution
!     A. Bogatchev: 03-09-25 Phasing to CY26_r4
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   08-Oct-2004  Phasing CY29
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVXG 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNORM(KLEVXG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMEAN(KLEVXG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAVE 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPNORMAVE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL GSTATS(1950,0)

DO JLEV=1,KLEVXG
  PNORM(JLEV)=PNORM(JLEV)+PMEAN(JLEV)
ENDDO
PAVE=SUM(PNORM(1:KLEVXG))
PAVE=PAVE/REAL(KLEVXG,JPRB)

CALL GSTATS(1950,1)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNORMAVE',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNORMAVE
