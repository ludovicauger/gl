SUBROUTINE SUFPSC2B(KFIELDS,KSTABF,KLENBF,KPROMA,KPCT)


#include "tsmbkind.h"


#ifdef DOC

!**** *SUFPSC2B*  - POST-PROCESSING BUFFER/WORKFILE CONTROL

!     PURPOSE.
!     --------
!        To setup control arrays a dimensions of a buffer or workfile
!        for horizontal post-processing purpose

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2B*

!        EXPLICIT ARGUMENTS
!        ------------------
!        INPUT : 
!          KFIELDS : number of fields in buffer/workfile
!          KPROMA : horizontal segmentation
!          KPCT   : number of packets in buffer/workfile
!        OUTPUT : 
!          KSTABF : start adresses of packets in buffer
!          KLENBF : buffer lenght

!        IMPLICIT ARGUMENTS
!        ------------------


!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS.

!     EXTERNALS.
!     ----------
!        NONE.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original 98-10-08 from SUFPSC2/SUFPIOS
!    R. El Khatib : 01-12-19 remove KLEN
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KFIELDS, KPROMA, KPCT
INTEGER_M, INTENT(OUT) :: KSTABF(KPCT), KLENBF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, JPCT


!     ------------------------------------------------------------------

!*       1. BUFFER LENGTH
!           -------------

ILEN=KPROMA*KFIELDS
KLENBF=ILEN*KPCT

!*       2. START ADRESS OF EACH PACKET IN BUFFER
!           --------------------------------------

DO JPCT=1,KPCT
  KSTABF(JPCT)=ILEN*(JPCT-1)
ENDDO

RETURN
END SUBROUTINE SUFPSC2B
