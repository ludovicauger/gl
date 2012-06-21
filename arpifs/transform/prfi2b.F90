SUBROUTINE PRFI2B(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
                  &PAIA,PSIA,PGPB,PBUF,KDIM)

!**** *PRFI2B* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFI2B(..)

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KSTAB  - addresse for rows in Fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of Fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local zonal wavenumber
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - Fourier buffer
!                              PBUF  - IO buffer


!        Implicit arguments :  None.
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-07-01
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NLED1    ,NLED2    ,&
            &NSTALB   ,NSTAUB
USE YOMGEM   , ONLY : NDGLU
USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NPROCL
USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1


IMPLICIT NONE

LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFIELD,KLENB,KLENGPB,KM,KMLOC,KDIM
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(OUT) :: PAIA(KDIM,0:NLED1),PSIA(KDIM,0:NLED1)
REAL_B   ,INTENT(IN)  :: PGPB(:)
REAL_B   ,INTENT(IN)  :: PBUF(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS,  IOFF, ISL, ISTAN, ISTAS, JF, JGL


!     ------------------------------------------------------------------

!*       1.    EXTRACT SYM./ANTISYM. FIELDS FROM FOURIER ARRAY.
!              ------------------------------------------------

ISL=MAX(NDGNH-NDGLU(KM)+1,1)
IOFF=KLENB*KM

DO JGL=ISL,NDGNH
  IGLS=NDGLG+1-JGL
  IF (LMESSP) THEN
    ISTAN=(NSTAGT1B(NPROCL(JGL) )+NPNTGTB1(KMLOC,JGL ))*2*KFIELD
    ISTAS=(NSTAGT1B(NPROCL(IGLS))+NPNTGTB1(KMLOC,IGLS))*2*KFIELD
  ENDIF
!DIR$ IVDEP
!OCL    NOVREC
  DO JF=1,KFIELD*2
    IF(LDIO) THEN
      PAIA(JF,JGL)=PBUF(JF,JGL )-PBUF(JF,IGLS)
      PSIA(JF,JGL)=PBUF(JF,JGL )+PBUF(JF,IGLS)
    ELSEIF (.NOT.LMESSP) THEN
      PAIA(JF,JGL)=PGPB(KSTAB(JGL) +IOFF+JF)-PGPB(KSTAB(IGLS)+IOFF+JF)
      PSIA(JF,JGL)=PGPB(KSTAB(JGL) +IOFF+JF)+PGPB(KSTAB(IGLS)+IOFF+JF)
    ELSE
      PAIA(JF,JGL)=PGPB(ISTAN+JF)-PGPB(ISTAS+JF)
      PSIA(JF,JGL)=PGPB(ISTAN+JF)+PGPB(ISTAS+JF)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI2B
