SUBROUTINE FPEZO2M(CDCONF,LDLAG,PBUF,KLENBUF,KBLOCKS,LDIO,KIO,&
                   &KPCK,KEXP,KSTABUF)

#include "tsmbkind.h"

USE YOMMUL   , ONLY : MLAT

#ifdef DOC

! FPEZO2M:  Multitasking interface for ezone computations

! **      Purpose:
!         --------
!           looping call of EPOS/ENDEPOS

!**      Interface.
!        ----------
!        *CALL* *FPEZO2M(CDCONF,LDLAG,PBUF,KLENBUF,KBLOCKS,LDIO,KIO,KPCK,KEXP,KSTABUF)

!        Explicit arguments :
!        ------------------
!          CDCONF : configuration of work
!          LDLAG  :  .FALSE. <=> call EPOS to fill biperiodicisation buffer
!                    .TRUE. <=> call ENDEPOS to correct fields after biperiodicisation
!          PBUF   : LDLAG=.FALSE.<=> biperiodicisation buffer (output)
!                   LDLAG=.TRUE.<=> 2ndary E-zone buffer (input)
!          KLENBUF: buffer length          "
!          KBLOCKS: number of blocks
!          LDIO   : .TRUE. if I/O scheme on biperiodicisation/2ndary E-zone data
!          KIO    : workfile unit number for biperiodicisation/2ndary E-zone data
!          KPCK   : packing factor for biperiodicisation/2ndary E-zone data
!          KEXP   : number of bits for expnt when packing biperiodicisation/2ndary E-zone data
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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT

LOGICAL,   INTENT(IN)    :: LDLAG, LDIO
INTEGER_M,   INTENT(IN)    :: KLENBUF, KBLOCKS, KPCK, KEXP, KIO
INTEGER_M,   INTENT(IN)    :: KSTABUF(KBLOCKS)
CHARACTER, INTENT(IN)    :: CDCONF*1
REAL_B,      INTENT(INOUT) :: PBUF(KLENBUF)

!     IBLOCK : current block number

INTEGER_M :: IBLOCK
!     ------------------------------------------------------------------

!*       1.    LOOP ON BLOCKS
!              --------------

IBLOCK=0
DO WHILE (IBLOCK < KBLOCKS)
  IBLOCK=INCINT(MLAT,1)
  IF (.NOT.LDLAG) THEN
    CALL EPOS(IBLOCK,CDCONF,PBUF,KLENBUF,KIO,KPCK,KEXP,LDIO,KSTABUF(IBLOCK))
  ELSE
    CALL ENDEPOS(IBLOCK,CDCONF,PBUF,KLENBUF,KIO,KPCK,KEXP,LDIO,&
     &KSTABUF(IBLOCK))
  ENDIF
ENDDO

RETURN
END SUBROUTINE FPEZO2M
