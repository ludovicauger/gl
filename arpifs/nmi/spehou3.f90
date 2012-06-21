SUBROUTINE SPEHOU3(PVORI,PDIVI,PHGTI,PFO,KVMO,KM)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LIOHOU
USE YOMDIM   , ONLY : NCMAX    ,NXMAX
USE YOMIOS   , ONLY : NIOSPH
USE YOMSPHB  , ONLY : SPHBUF   ,NSTASPHB

#ifdef DOC

!**** *SPEHOU3* - ROUTINE TO TRANSFORM FROM "STANDARD SPACE" TO
!                 HOUGH SPACE.

!     PURPOSE.   A SET OF "STANDARD SPACE" COEFFICIENTS IS USED
!     --------   TO CREATE THE CORRESPONDING SET OF FIELDS IN HOUGH
!                SPACE.

!**   INTERFACE.
!     ----------
!        *CALL* *SPEHOU3(PVORI,PDIVI,PHGTI,PFO,KVMO,KM)

!        EXPLICIT ARGUMENTS :  PVORI- VORTICITY            \
!        --------------------  PDIVI- DIVERGENCE           \ - INPUT
!                              PHGTI- GEOPOTENTIAL         \
!                              PFO  - HOUGH COMPONENTS       - OUTPUT
!                              KVMO - VERTICAL MODE INDEX    - INPUT
!                              KM   - ZONAL WAVENUMBER INDEX - INPUT
!        IMPLICIT ARGUMENTS :
!        --------------------

!     METHOD.   THE FIELDS ARE REORDERED AND NORMALIZED. WE GO INTO NORMAL
!     -------   MODE SPACE BY MULTIPLYING BY THE MATRIX CONSISTING OF THE
!               "STANDARD SPACE" EXPRESSED IN NORMAL MODES.THIS MATRIX HAS
!               BEEN PREVIOUSLY COMPUTED BY SUMODE3.

!     EXTERNALS.  REORDO3 - REORDER AND NORMALIZE FIELDS (TRUNCATION NXMAX)
!     ----------  MXMAOP  - MATRIX MULTIPLY ( using SGEMMX )
!                 MIO..   - IO ROUTINES

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        BILL HECKLEY                       *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-07
!        CLIVE TEMPERTON : 90-01-14 : SPEHOU => SPEHOU3
!        PASCAL MARQUET  : 91-02-15 : T"NCMAX" to T"NXMAX" (MIXED SCHEME)
!        MATS  HAMRUD    : 93-02-08 : MULTITASKING, IO-SCHEME
!        LARS  ISAKSEN   : 94-11-11 : MULTITASKING MOVED TO HIGHER LEVEL
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM
INTEGER_M :: KVMO


REAL_B :: PVORI(2*(NCMAX+1-KM)),PDIVI(2*(NCMAX+1-KM)),PHGTI(2*(NCMAX+1-KM))
REAL_B :: ZFO(6*(NXMAX+1-KM)),PFO(6*(NXMAX+1-KM))
REAL_B :: ZVSPH(((3*(NXMAX+1)*3*(NXMAX+1)-1)/512+1)*512)
INTEGER_M :: LOC

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IORDR, IREC, IRLEN

!     ------------------------------------------------------------------

!*       1.    RE-ORDER AND NORMALIZE FIELDS.
!              ------------------------------

CALL REORDO3(ZFO,PVORI,PDIVI,PHGTI,KVMO,KM,1)

!     ------------------------------------------------------------------

!        2.    GO INTO NORMAL MODE SPACE.
!              --------------------------


IREC=(KVMO-1)*(NXMAX+1)+KM+1
IORDR=3*(NXMAX-KM+1)
IF(LIOHOU) THEN
  IBUF=LOC(ZVSPH)
  IRLEN=((IORDR*IORDR-1)/512+1)*512
  CALL MIOREAD(NIOSPH,IREC,IRLEN,IBUF,'WAIT')
  CALL MXMAOP(ZVSPH,1,IORDR,ZFO,2,1,PFO,2,1,IORDR,IORDR,2)
ELSE
  CALL MXMAOP(SPHBUF(NSTASPHB(IREC)+1),1,IORDR,ZFO,2,1,PFO,2,1,IORDR,IORDR,2)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPEHOU3


