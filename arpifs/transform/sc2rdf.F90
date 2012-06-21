SUBROUTINE SC2RDF(KGL1,KGL2,KFIELDS,KSTAB,&
                  &PGPB,KLENGPB,PGA,KSTRIDE,KFFIELDS)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NMEN
USE YOMSC2   , ONLY : NSTABUF

#ifdef DOC

!**** *SC2RDF* - Read in Fourier data before inverse Fourier transform

!     Purpose.  Read in Fourier data before inverse Fourier transform
!     --------

!**   Interface.
!     ----------
!       *CALL* *SC2RDF(...)*

!        Explicit arguments :  
!        --------------------  KGL1 - first latitude
!                              KGL2 - last latitude
!                              KFIELDS - number of fields in PGA
!                              KSTAB - start addresses in Fourier buffer
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!                              PGA - grid point array
!                              KSTRIDE - Buffer stride
!                              KFFIELDS -  dimension for max number of fields 

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   SC2RDFB - basic copying routine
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
!        Modified : 93-05-25 M.Hamrud (reduce unesseccery IO)
!        Modified : 94-04-06 R. El Khatib (KSTRIDE instead of LDDERR)
!        =99-03-29= Deborah Salmond  JUMP in FTINV changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



INTEGER_M,INTENT(IN)  :: KGL1,KGL2,KFIELDS
INTEGER_M,INTENT(IN)  :: KFFIELDS
REAL_B   ,INTENT(IN)  :: PGPB(:)
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
INTEGER_M,INTENT(IN)  :: KLENGPB,KSTRIDE
REAL_B   ,INTENT(OUT) :: PGA(KFFIELDS,NPROMAG)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLKS, ILAT, ILEN, IREC, ISTADR, ISTGB, IZBUF, JGL


INTERFACE
#include "sc2rdfb.h"
END INTERFACE

!$OMP PARALLEL PRIVATE(JGL,ISTADR,ISTGB,ILAT)
!$OMP DO SCHEDULE(STATIC,1)
DO JGL=KGL1,KGL2
  ISTADR=NSTABUF(JGL)
  IF (LMESSP) THEN
    ISTGB=0
  ELSE
    ISTGB=KSTAB(JGL)
  ENDIF
  ILAT=JGL
  CALL SC2RDFB(KFIELDS,ILAT,ISTADR,ISTGB,KSTRIDE,KLENGPB,&
   &PGA,PGPB,KFFIELDS)
ENDDO
!$OMP END DO
!$OMP END PARALLEL

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2RDF



