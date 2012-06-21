SUBROUTINE SC2RDFBAD(KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,&
                     &KLENGPB,PREEL,PGPB,KFFIELDS)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMAG  ,NFLTGT
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NMEN
USE YOMGT0B  , ONLY : NSTAGT0B ,MSTABF   ,NPNTGTB0
USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2RDFBAD* - Copy data from IO buffer into grid-point array

!     Purpose.
!     --------
!        To Copy data from IO buffer into grid-point array.
!        Alternetivly copy from fourier buffer to grid-point array.

!**   Interface.  *SC2RDFBAD(....)
!     ----------


!        Explicit arguments : 
!        --------------------  KFIELDS - number of fields to be copied
!                              KSTADR - start adress in grid-point array
!                              KSTGB - start adress in Fourier buffer
!                              KSTRIDE - buffer stride
!                              KLENGPB - dimension of PGPB
!                              PREEL - grid point buffer
!                              PGPB   - fourier buffer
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
!        Original  : 91-10-01
!        L.Isaksen : 96-02-20 Adapted for Message Passing
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KFIELDS,KLAT,KSTADR,KSTGB,KSTRIDE,KLENGPB
INTEGER_M,INTENT(IN)  :: KFFIELDS
REAL_B   ,INTENT(OUT) :: PGPB(:)
REAL_B   ,INTENT(IN)  :: PREEL(KFFIELDS,NPROMAG)
END SUBROUTINE SC2RDFBAD
