SUBROUTINE SUFPDIM


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSSCVA
USE YOMDIM   , ONLY : NFPASS   ,NFLEVG
USE YOMFPC   , ONLY : LFPHUM   ,LFPWAT   ,LFPICE   ,LFPCFR   ,LFPO3    ,&
            &LFPNHPD  ,LFPNHVD  ,LFPNHVW
USE YOMAFN   , ONLY : TFP_LNSP ,TFP_SP   ,TFP_FIS  ,TFP_U    ,TFP_V    ,&
           &TFP_T    ,TFP_Q    ,TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_O3MX ,&
           &TFP_VW   ,TFP_WWS  ,TFP_PD   ,TFP_SCVA ,TFP_DYNDS   
USE YOMCT0   , ONLY : LFPOS

#ifdef DOC

!**** *SUFPDIM*  - INITIALIZE FULL-POS DIMENSIONING FOR DYNAMICS

!     PURPOSE.
!     --------
!        Setup the list of primitive variables for the post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDIM*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPC

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-01-20 Thierry Bergot (spectral filtering for all
!                   fields in PV levels except wind component and Psi/Khi)
!        R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib : 98-08-14 reestablish missing preliminary scan 'M' if 
!                       post-processing on height or eta levels exists.
!        R. El Khatib 98-08-14 Simplify scan controls
!        R. El Khatib : 99-03-09 Simplify fullpos control
!        D.Dent       99-05-06 Support for log surface pressure
!        R. El Khatib : 00-08-18 derived types
!        D. Dent      00-04-12 Support for computation of Montgomery geopotential
!        R. El Khatib : 01-08-07 Pruning options
!        R. El Khatib : 02-01-22 Substantial cleaning
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS

INTEGER_M :: JVAR

! -------------------------------------------------------------------------

IF (LFPOS.AND.NFPASS > JPOSSCVA) THEN
  CALL ABOR1 ('SUFPDIM :TOO MANY PASSIVE SCALARS FOR POST-PROCESSING')
ENDIF

!*       1.  Setup the list of primitive variables for the post-processing

! Ln(Ps)
TFP_LNSP%ILMOD=1 ; TFP_DYNDS(TFP_LNSP%ICOD)%ILMOD=1
! Surface geopotential
TFP_FIS%ILMOD=1 ; TFP_DYNDS(TFP_FIS%ICOD)%ILMOD=1
! U & V
TFP_U%ILMOD=NFLEVG ; TFP_DYNDS(TFP_U%ICOD)%ILMOD=NFLEVG
TFP_V%ILMOD=NFLEVG ; TFP_DYNDS(TFP_V%ICOD)%ILMOD=NFLEVG
! T
TFP_T%ILMOD=NFLEVG ; TFP_DYNDS(TFP_T%ICOD)%ILMOD=NFLEVG
! Q
IF (LFPHUM) THEN
  TFP_Q%ILMOD=NFLEVG ; TFP_DYNDS(TFP_Q%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPWAT) THEN
! Liquid water
  TFP_W%ILMOD=NFLEVG ; TFP_DYNDS(TFP_W%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPICE) THEN
! Ice
  TFP_S%ILMOD=NFLEVG ; TFP_DYNDS(TFP_S%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPCFR) THEN
! Cloud fraction
  TFP_CLF%ILMOD=NFLEVG ; TFP_DYNDS(TFP_CLF%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPO3) THEN
! Ozone ratio
  TFP_O3MX%ILMOD=NFLEVG ; TFP_DYNDS(TFP_O3MX%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPNHPD) THEN
! NH Pressure departure
  TFP_PD%ILMOD=NFLEVG ; TFP_DYNDS(TFP_PD%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPNHVD.OR.LFPNHVW) THEN
! True vertical velocity ON UPPER HALF LEVELS +  True vertical velocity ON SURFACE
  TFP_VW%ILMOD=NFLEVG ; TFP_DYNDS(TFP_VW%ICOD)%ILMOD=NFLEVG
  TFP_WWS%ILMOD=1 ; TFP_DYNDS(TFP_WWS%ICOD)%ILMOD=1
ENDIF
DO JVAR=1,NFPASS
  TFP_SCVA(JVAR)%ILMOD=NFLEVG ; TFP_DYNDS(TFP_SCVA(JVAR)%ICOD)%ILMOD=NFLEVG
ENDDO

RETURN
END SUBROUTINE SUFPDIM
