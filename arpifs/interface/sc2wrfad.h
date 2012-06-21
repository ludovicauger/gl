SUBROUTINE SC2WRFAD(LDIO,CDCONF,KGL1,KGL2,KSTAB,KLENB,&
                  &KFIELDS,PGA,PGPB,KLENGPB,KFFIELDS)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NMEN
USE YOMIOS   , ONLY : NIOFOU1  ,NUBLDTCA ,NUBLDTCB
USE YOMSC2   , ONLY : NSTABUF
USE YOMGT0B  , ONLY : NSTAGT1B ,MSTABF   ,NPNTGTB0
USE YOMMP    , ONLY : NPROCM

#ifdef DOC

!**** *SC2WRFAD* - write out Fourier data for scan 2

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SC2WRFAD(...)*

!        Explicit arguments :  LDIO   - .TRUE. if IO scheme
!        --------------------  CDCONF - configuration of work (see doc.)
!                              KGL1 - first row of latitude
!                              KGL2 - last row of latitude
!                              KSTAB - start addresses in Fourier buffer
!                              KLENB  - dimension of ZDFBUF
!                              KFIELDS- number of fields in PGA
!                              PGA  - gridpoint array
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!                              KFFIELDS -  dimension for max number of fields 
!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------   MIOREAD  - read  in  buffer (MIO routine)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original  : 91-10-01
!        M. Hamrud : 93-11-19 Use only one Fourier file
!        L. Isaksen: 96-02-20 Adapted for Message Passing
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



CHARACTER*1 CDCONF
LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENB,KLENGPB
INTEGER_M,INTENT(IN)  :: KFFIELDS
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(OUT) :: PGA(KFFIELDS,NPROMAG)
REAL_B   ,INTENT(IN)  :: PGPB(:)
END SUBROUTINE SC2WRFAD
