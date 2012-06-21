SUBROUTINE SUFPSC2B(KFIELDS,KSTABF,KLENBF,KLEN,KPROMA,KPCT)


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
!          KLENBF : buffer lenght for buffer
!          KLEN   : allocated length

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,   INTENT(IN) :: KFIELDS, KPROMA, KPCT

INTEGER_M, INTENT(OUT) :: KSTABF(KPCT), KLENBF, KLEN

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, JPCT


!     ------------------------------------------------------------------




!*       2. BUFFER LENGTH & I/O PARAMETRES
!           ------------------------------


ILEN=KPROMA*KFIELDS
KLENBF=ILEN*KPCT
KLEN=ILEN*KPCT



!*       4. COMPUTE START ADRESS OF EACH PACKET IN BUFFER
!           ---------------------------------------------

DO JPCT=1,KPCT
  KSTABF(JPCT)=ILEN*(JPCT-1)
ENDDO


RETURN
END SUBROUTINE SUFPSC2B
