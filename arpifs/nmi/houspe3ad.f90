SUBROUTINE HOUSPE3AD(PFI,PVORO,PDIVO,PHGTO,KVMO,KM)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LIOHOU
USE YOMDIM   , ONLY : NCMAX    ,NXMAX
USE YOMIOS   , ONLY : NIOHOU
USE YOMHOUB  , ONLY : HOUBUF   ,NSTAHOUB

#ifdef DOC
!**** *HOUSPE3AD* - ROUTINE TO FORM SPECTRAL FIELDS FROM DEFINED
!                  HOUGH COEFFICIENTS, FOR A GIVEN VERTICAL MODE.ADJOINT

!     PURPOSE.   TRANSFORM FROM HOUGH SPACE TO "STANDARD SPACE"
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *HOUSPE3AD(PFI,PVORO,PDIVO,PHGTO,KVMO,KM)*

!        EXPLICIT ARGUMENTS :  PFI - HOUGH COMPONENTS         - OUTPUT
!                              PVORO- VORTICITY            \
!                              PDIVO- DIVERGENCE           \  - INPUT
!                              PHGTO- GEOPOTENTIAL         \
!                              KVMO - VERTICAL MODE INDEX     - INPUT
!                              KM   - ZONAL WAVE NUMBER INDEX - INPUT
!        IMPLICIT ARGUMENTS
!        --------------------

!   METHOD.     THE SPECTRUM OF HOUGH MODES IS INPUT THROUGH PFI.
!   -------     THIS SPECTRUM IS THEN PROJECTED BACK INTO "STANDARD SPACE"
!               BY MULTIPLYING BY THE MATRIX CONTAINING THE NORMAL MODES.
!               THIS MATRIX HAS BEEN PREVIOUSLY COMPUTED BY SUMODE3. THE
!               FIELDS ARE PUT INTO PVOR-PHGT.


!     EXTERNALS.  REORDO3AD - REORDER AND NORMALIZE FIELDS
!     ----------  MIO...  - IO ROUTINES
!                 MXMAOP  - MATRIX MULTIPLY ( SGEMMX )

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-NOEL THEPAUT  *METEO FRANCE EERM/CRMD*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-03-15
!        MATS  HAMRUD    : 93-02-08 : MULTITASKING, IO-SCHEME
!        LARS  ISAKSEN   : 95-01-10 : MULTITASKING MOVED TO HIGHER LEVEL
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM
INTEGER_M :: KVMO


REAL_B :: PVORO(2*(NCMAX+1-KM)),PDIVO(2*(NCMAX+1-KM)),PHGTO(2*(NCMAX+1-KM))
REAL_B :: PFI(6*(NXMAX+1-KM)),ZF2(6*(NXMAX+1-KM))
REAL_B :: ZVHOU(((3*(NXMAX+1)*3*(NXMAX+1)-1)/512+1)*512)
INTEGER_M :: LOC

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IORDR, IREC, IRLEN, JJ


!     ------------------------------------------------------------------

!*       0.    INITIALIZE LOCAL ARRAY TO 0.
!              -----------------------------
DO JJ=1,6*(NXMAX+1-KM)
  ZF2(JJ)=_ZERO_
ENDDO
!     ------------------------------------------------------------------

!*       2.    REPLACE STATE VARIABLES.
!              ------------------------


CALL REORDO3AD(ZF2,PVORO,PDIVO,PHGTO,KVMO,KM,-1)

!     ------------------------------------------------------------------

!*       1.    GO BACK TO SPECTRAL SPACE.
!              --------------------------


IREC=(KVMO-1)*(NXMAX+1)+KM+1
IORDR=3*(NXMAX-KM+1)
IF(LIOHOU) THEN
  IBUF=LOC(ZVHOU)
  IRLEN=((IORDR*IORDR-1)/512+1)*512
  CALL MIOREAD(NIOHOU,IREC,IRLEN,IBUF,'WAIT')
  CALL MXMAOP(ZVHOU,IORDR,1,ZF2,2,1,PFI,2,1,IORDR,IORDR,2)
ELSE
  CALL MXMAOP(HOUBUF(NSTAHOUB(IREC)+1),IORDR,1,ZF2,2,1,PFI,2,1,IORDR,IORDR,2)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HOUSPE3AD


