SUBROUTINE NEWFA(KNBARP,CDNMCA,KUNTIN,CDFN,LDIMST,KNIMES,CDIDEN,KDATE)

#include "tsmbkind.h"

#ifdef DOC

!**** *NEWFA*  - Open a new file Arpege

!     Purpose.
!     --------
!           To open a new file Arpege/Aladin

!**   Interface.
!     ----------
!        *CALL* *NEWFA(...)*

!        Explicit arguments :
!        ------------------
!        INPUT:
!         KNBARP  - Number of fields expected to be written
!         CDNMCA  - file frame
!         KUNTIN  - file unit number
!         CDFN    - file name
!         LDIMST  - .TRUE. to print out figures at close. 
!         KNIMES  - Message level
!         CDIDEN  - file identificator
!         KDATE  - date to write

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls 'FA' and LFI routines.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 98-02-12
!        Modified : 98-12-31 R. El Khatib (Revised)
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE



INTEGER_M,     INTENT(IN) :: KNBARP, KUNTIN, KNIMES
INTEGER_M,     INTENT(IN) :: KDATE(11)
CHARACTER*(*), INTENT(IN) :: CDNMCA, CDFN, CDIDEN
LOGICAL,       INTENT(IN) :: LDIMST

CHARACTER*3 CLSTTU

!     LOCAL INTEGER SCALARS
INTEGER_M :: INBARI, IREP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLERFA, LLNOM


!     ------------------------------------------------------------------

!*    1.    OPEN A NEW FILE.
!           ---------------

INBARI=0
LLERFA=.TRUE.
LLNOM=.TRUE.
CLSTTU='NEW'
CALL FAITOU(IREP,KUNTIN,LLNOM,CDFN,CLSTTU,LLERFA,LDIMST &
 &,KNIMES,KNBARP,INBARI,CDNMCA)
CALL LFIMST(IREP,KUNTIN,.FALSE.)


!*    2.    SET FILE IDENTIFICATOR
!           ----------------------

IF (CDIDEN /= ' ') THEN
  CALL FAUTIF(IREP,KUNTIN,CDIDEN)
ENDIF


!*    3.    WRITE THE DATE
!           --------------

CALL FANDAR(IREP,KUNTIN,KDATE)


RETURN
END SUBROUTINE NEWFA
