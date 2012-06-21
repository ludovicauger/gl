SUBROUTINE CNT3TL

!**** *CNT3TL*  - LEVEL 3 CONTROL ROUTINE OF THE MODEL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CNT3TL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-09-25 p.c and JN.T - remove useless logic
!        Modified : 93-04-13 L. Labbe - Initialize grid point orography
!        Modified : 94-03-09 L. Labbe - Use of NMI after the run (821)
!        Modified : 94-08-05 J.N. Thepaut - Filter for the variational jobs.
!        Bouttier : 00-06-12 protect against clouds
!     ----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMSENS  , ONLY : NGNMI
USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LNMIRQ   ,LNPROJ
USE YOMDIM   , ONLY : LGPUA, LGPL, LGPI, LGPA, NFGPUA
USE YOMMP    , ONLY : NUMVMO


IMPLICIT NONE

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS, check and start.
!              --------------------------------------------

WRITE(UNIT=NULOUT,FMT='('' START CNT3TL'')')
CALL SU3YOM

IF (LGPUA.OR.LGPL.OR.LGPI.OR.LGPA.OR.(NFGPUA>0)) &
  CALL ABOR1('ERROR CNT3TL - clouds not yet supported by TL model')

CALL CSTA

!      -----------------------------------------------------------

!*       4.    FILTERING. 
!              ----------


!*       4.1   NORMAL MODE INITIALIZATION.
!              ---------------------------

IF (NGNMI == 0)THEN
  IF (LNMIRQ) THEN
    CALL CNMITL
  ELSEIF (LNPROJ) THEN
    CALL FLTMODE(NVMOD,NVMODPP,NUMVMO)
  ENDIF
ENDIF

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

CALL CNT4TL
!      -----------------------------------------------------------

!*       6.    NORMAL MODE INITIALIZATION.
!              ---------------------------

IF (LNMIRQ.AND.NGNMI == 1) THEN
  CALL CNMITL
ENDIF
WRITE(UNIT=NULOUT,FMT='('' END CNT3TL'')')

RETURN
END SUBROUTINE CNT3TL
