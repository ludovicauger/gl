SUBROUTINE SC2RDFB(LDIO,KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB,&
                   &PREEL,PGPB,PIFBUF,KLENB,KFFIELDS)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NPROMAG
USE YOMGEM   , ONLY : NMEN
USE YOMGT0B  , ONLY : NSTAGT0B ,MSTABF   ,NPNTGTB0
USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2RDFB* - Copy data from IO buffer into grid-point array

!     Purpose.
!     --------
!        To Copy data from IO buffer into grid-point array.
!        Alternetivly copy from fourier buffer to grid-point array.

!**   Interface.  *SC2RDFB(...)
!     ----------


!        Explicit arguments :  LDIO  - .TRUE. if IO scheme
!        --------------------  KFIELDS - number of fields to be copied
!                              KSTADR - start adress in grid-point array
!                              KSTGB - start adress in Fourier buffer
!                              KSTRIDE - buffer stride
!                              KLENGPB - dimension of PGPB
!                              PREEL - grid point buffer
!                              PGPB   - fourier buffer
!                              PIFBUF - IO buffer
!                              KLENB  - first dimension of PIFBUF
!                              KFFIELDS -  dimension for max number of fields 

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-01
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        =99-03-29= Deborah Salmond  JUMP in FTINV changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB
INTEGER_M,INTENT(IN)  :: KFFIELDS
INTEGER_M,INTENT(IN)  :: KLENB
REAL_B   ,INTENT(IN)  :: PIFBUF(KLENB)
REAL_B   ,INTENT(IN)  :: PGPB(:)
REAL_B   ,INTENT(OUT) :: PREEL(KFFIELDS,NPROMAG)
END SUBROUTINE SC2RDFB
