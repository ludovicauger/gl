      SUBROUTINE EXTGPFT(KFLD,KFLDM,KMFIELDS,
     &                   KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                   PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,
     &                   KPCKF,KEXPB,PREAL)

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON
      USE YOMSC2   , ONLY : NSLBR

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER,INTENT(INOUT) :: KFLD
      INTEGER,INTENT(OUT)   :: KFLDM
      INTEGER,INTENT(IN)    :: KMFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP
      LOGICAL,INTENT(IN)    :: LDIOGP
      INTEGER,INTENT(IN)    :: KLENGPB,KPCKF,KEXPB
      INTEGER,INTENT(IN)    :: KSTAGPB(NDGSA:NSLBR),KFLDPTP(KGP)
      REAL   ,INTENT(IN)    :: PGPBUF(:)
      REAL   ,INTENT(OUT)   :: PREAL(NDLON*(NDGL+2),KMFIELDS)

! === END OF INTERFACE BLOCK ===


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
      IF(KFLDM.EQ.1) THEN
        IFIELDS=MIN(KGP-KFLD+1,KMFIELDS)
        CALL EXTGPF(IFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &   PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KFLD,
     &   KPCKF,KEXPB,PREAL)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTGPFT
