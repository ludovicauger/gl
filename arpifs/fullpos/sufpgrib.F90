SUBROUTINE SUFPGRIB

!**** *SUFPGRIB* - Routine to intitialize parameters for GRIB coding
!                - used for full-pos output file

!     Purpose.
!     --------
!         Set up parameters for GRIB coding including GRIB codes
!     for all parameters.

!**   Interface.
!     ----------
!        *CALL* *SUFPGRIB*

!        Explicit arguments :  None.
!        --------------------

!     Method.  
!     -------  

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-01

!     Modifications.
!     --------------
!      Modified : 01-05-31  D. Richardson - multi-analysis stream
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      S. Serrar    : 05-06-23 missing values to -9999.
!                     (in case section 3 defined for GRIB)
!      K. Yessad (Jan 2010): remove useless variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_GRIB_CODES,ONLY : NGRBMX2T,NGRBMN2T,NGRB10FG,NGRBMXTPR,NGRBMNTPR
USE YOMGRIB  , ONLY : NSTEPLPP, MSMAXNP
USE YOMFPG   , ONLY : NFPMAX  

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL :: LLFIRST=.TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPGRIB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------

IF(NFPMAX(1) >= 213) THEN
  MSMAXNP=20
ELSE
  MSMAXNP=MIN(10,NFPMAX(1))
ENDIF

MSMAXNP=MIN(MSMAXNP,NFPMAX(1))

!     ------------------------------------------------------------------

!*       1.    SET TIME OF PREVIOUS P.P. TO 0 FOR ALL GRIB CODES.
!              --------------------------------------------------

IF(LLFIRST) THEN
  NSTEPLPP(:,2) = 0
  NSTEPLPP(1,1) = NGRBMX2T
  NSTEPLPP(2,1) = NGRBMN2T
  NSTEPLPP(3,1) = NGRB10FG
  NSTEPLPP(4,1) = NGRBMXTPR
  NSTEPLPP(5,1) = NGRBMNTPR
  LLFIRST=.FALSE.
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPGRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPGRIB
