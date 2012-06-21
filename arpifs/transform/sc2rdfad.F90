SUBROUTINE SC2RDFAD(KGL1,KGL2,KFIELDS,KSTAB,&
           &PGPB,KLENGPB,PGA,LDDERR,KFFIELDS)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NPROMAG  ,NSTALB   ,NSTAUB   ,LADER
USE YOMIOS   , ONLY : NUBLITB  ,NUBLITD
USE YOMGEM   , ONLY : NMEN
USE YOMSC2   , ONLY : NSTABUF

#ifdef DOC

!**** *SC2RDFAD* - Read in Fourier data before inverse Fourier transform

!     Purpose.  Read in Fourier data before inverse Fourier transform
!     --------

!**   Interface.
!     ----------
!       *CALL* *SC2RDFAD(...)*

!        Explicit arguments : 
!        --------------------  KGL1 - first latitude
!                              KGL2 - last latitude
!                              KFIELDS - number of fields in PGA
!                              KSTAB - start addresses in Fourier buffer
!                              PGPB   - fourier buffer
!                              KLENGPB - dimension of PGPB
!                              PGA - grid point array
!                              LDDERR - .TRUE. if derivatives req.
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
!        Original  : 91-10-01
!        MPP Group : 96-02-02 Adapted for Message Passing
!        =99-03-29= Deborah Salmond  JUMP in FFT changed to 1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS

!     DUMMY LOGICAL SCALARS
LOGICAL LDDERR




CHARACTER*1 CDCONF
INTEGER_M,INTENT(IN)  :: KGL1,KGL2,KFIELDS,KLENGPB
INTEGER_M,INTENT(IN)  :: KFFIELDS
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(IN)  :: PGA(KFFIELDS,NPROMAG)
REAL_B   ,INTENT(OUT) :: PGPB(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILAT, ILEN, IREC, ISTADR, ISTGB, ISTRIDE, JGL


INTERFACE
#include "sc2rdfbad.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       2.    COPY VARIABLES.
!              ---------------

DO JGL=KGL1,KGL2
  ISTADR=NSTABUF(JGL)
  IF( .NOT.LMESSP ) ISTGB=KSTAB(JGL)
  ILAT=JGL
  IF(LADER.AND.LDDERR) THEN
    ISTRIDE=NUBLITD
  ELSE
    ISTRIDE=NUBLITB
  ENDIF
  CALL SC2RDFBAD(KFIELDS,ILAT,ISTADR,ISTGB,ISTRIDE,KLENGPB,&
   &PGA,PGPB,KFFIELDS)

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2RDFAD







