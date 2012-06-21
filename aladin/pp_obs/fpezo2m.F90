SUBROUTINE FPEZO2M(CDCONF,LDLAG,PBUF,KLENBUF,KBLOCKS,KSTABUF)

#include "tsmbkind.h"


#ifdef DOC

! FPEZO2M:  Multitasking interface for ezone computations

! **      Purpose:
!         --------
!           looping call of EPOS/ENDEPOS

!**      Interface.
!        ----------
!        *CALL* *FPEZO2M(CDCONF,LDLAG,PBUF,KLENBUF,KBLOCKS,KSTABUF)

!        Explicit arguments :
!        ------------------
!          CDCONF : configuration of work
!          LDLAG  :  .FALSE. <=> call EPOS to fill biperiodicisation buffer
!                    .TRUE. <=> call ENDEPOS to correct fields after biperiodicisation
!          PBUF   : LDLAG=.FALSE.<=> biperiodicisation buffer (output)
!                   LDLAG=.TRUE.<=> 2ndary E-zone buffer (input)
!          KLENBUF: buffer length          "
!          KBLOCKS: number of blocks
!          KSTABUF: start adress of blocks in biperiodicisation/2ndary E-zone buffer

!        Implicit arguments :  see USE above
!        --------------------

!        Externals: EPOS, ENDEPOS
!        ---------
!     Author.
!     -------
!        G. Radnoti

!     Modifications.
!     --------------
!        Original : 98-09-29
!    R. El Khatib : 99-02-18 cleanups
!    R. Randriamampianina 00-11-02 remove two arguments KIO and LDIO
!    R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT

LOGICAL,   INTENT(IN)    :: LDLAG
INTEGER_M, INTENT(IN)    :: KLENBUF, KBLOCKS
INTEGER_M, INTENT(IN)    :: KSTABUF(KBLOCKS)
CHARACTER, INTENT(IN)    :: CDCONF*1
REAL_B,    INTENT(INOUT) :: PBUF(KLENBUF)

!     IBLOCK : current block number

INTEGER_M :: IBLOCK
!     ------------------------------------------------------------------

!*       1.    LOOP ON BLOCKS
!              --------------

IBLOCK=0
DO WHILE (IBLOCK < KBLOCKS)
  IBLOCK=IBLOCK+1
  IF (.NOT.LDLAG) THEN
    CALL EPOS(IBLOCK,CDCONF,PBUF,KLENBUF,KSTABUF(IBLOCK))
  ELSE
    CALL ENDEPOS(IBLOCK,CDCONF,PBUF,KLENBUF,KSTABUF(IBLOCK))
  ENDIF
ENDDO

RETURN
END SUBROUTINE FPEZO2M
