SUBROUTINE WRSPBUF(PSPA3,PSPA2,KIND)

!**** *WRSPBUF*  - write out additional spectral arrays

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *WRSPBUF(..)*

!        Explicit arguments :      PSPA3 - multilevel spectral array
!        --------------------      PSPA2 - single-level spectral array
!                                  KIND  - index


!        Implicit arguments :      None.
!        --------------------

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
!        M.Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-03-22 (From WRSPEC)
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!                   95-10-12 F. Veerse  - NFLEV/NFLSUR correction
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,NS3D     ,NS2D
USE YOMIOS   , ONLY : NIOSPBUF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KIND


REAL_B :: PSPA3(NFLSUR,NSPEC2,NS3D)
REAL_B :: PSPA2(NSPEC2,NS2D)
INTEGER_M :: LOC

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB, IBUFLEN, ILEN, IMAXRECS, INUMB, IREC, IUSERS, IZBUFF


!     ------------------------------------------------------------------

!*       1.    OPEN FILE
!              ---------


IMAXRECS=6
IUSERS  =1
INUMB=1
IZBUFF=0
IBUFLEN=0
CALL MIOBUFR(NIOSPBUF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
CALL MIOSREC(NIOSPBUF,-1,0,IMAXRECS,0,0)


!     ------------------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA
!              -------------------


IREC=2*KIND-1
IB  =LOC(PSPA3)
ILEN=NS3D*NSPEC2*NFLSUR
CALL MIOWRITE(NIOSPBUF,IREC,ILEN,IB,'WAIT')
IREC=2*KIND
IB  =LOC(PSPA2)
ILEN=NS2D*NSPEC2
CALL MIOWRITE(NIOSPBUF,IREC,ILEN,IB,'WAIT')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRSPBUF
