SUBROUTINE EXTGPFT (KFLD,KFLDM,KMFIELDS,PGPBUF,KFLDPTP,PREAL)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA
USE YOMSC2   , ONLY : NSLBR
USE YOMGEM   , ONLY : NGPTOTG
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer
USE YOMCT0   , ONLY : NPROC


#ifdef DOC

!**** *EXTGPFT  - controls calling EXTGPFT

!     Purpose.
!     --------
!     Gets the next field from the gridpoint buffers. If the field
!     has not yet been extracted calls EXTGPF to extract more fields.
!     Updates the pointer to the field in PREAL.

!**   Interface.
!     ----------
!        *CALL* *EXTGPTF(.. )

!        Explicit arguments : KFLD - number of field to get (input/output)
!        -------------------- KFLDM - pointer to field (output)
!                             for the rest see EXTGPF

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   EXTGPF - get fields from gridpoint work file
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-01
!        M.Hamrud : 95-10-15 Interface block
!    R. El Khatib : 99-12-28 remove poles rows
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


TYPE(gridpoint_buffer), INTENT(IN)    :: PGPBUF
INTEGER_M,INTENT(INOUT) :: KFLD
INTEGER_M,INTENT(OUT)   :: KFLDM
INTEGER_M,INTENT(IN)    :: KMFIELDS
INTEGER_M,INTENT(IN)    :: KFLDPTP(PGPBUF%IFIELDS)
REAL_B   ,INTENT(OUT)   :: PREAL(NGPTOTG,KMFIELDS)

! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIELDS

LOGICAL :: LLCOM
INTEGER_M :: IDIMG, INFL, INFD(NPROC), IFLDOFF(NPROC)


INTERFACE
#include "extgpf.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    GET FIELD.
!              ----------


!        1.1   CHECK IF FIELD AVAILABLE, UPDATE POINTER
KFLD=KFLD+1
KFLDM=MOD(KFLD-1,KMFIELDS)+1

!        1.2   GET MORE FIELDS FROM WORK FILE.
IF(KFLDM == 1) THEN
  IFIELDS=MIN(PGPBUF%IFIELDS-KFLD+1,KMFIELDS)
  LLCOM=.FALSE.
  IDIMG=NGPTOTG
  INFL=KMFIELDS
  CALL EXTGPF(IFIELDS,PGPBUF,KFLDPTP,KFLD,PREAL,INFL,IDIMG,INFD,IFLDOFF,LLCOM)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXTGPFT
