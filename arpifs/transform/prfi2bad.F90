SUBROUTINE PRFI2BAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
                    &PAIA,PSIA,PGPB,PBUF,KDIM)

!**** *PRFI2BAD* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFI2BAD(..)*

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
!        L. Isaksen 96-02-20 - Adapted for Message Passing
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!        C. Temperton 99-06-15 - Bugfix for LMESSP=.FALSE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NLED1    ,NLED2    ,&
            &NSTALB   ,NSTAUB
USE YOMGEM   , ONLY : NDGLU
USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1
USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NPROCL


IMPLICIT NONE

LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFIELD,KLENB,KLENGPB,KM,KMLOC,KDIM
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(IN)  :: PAIA(KDIM,0:NLED1),PSIA(KDIM,0:NLED1)
REAL_B   ,INTENT(OUT) :: PGPB(:)
REAL_B   ,INTENT(OUT) :: PBUF(:,:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS,  IOFF, ISL, ISTAN, ISTAS, JF, JGL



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
  DO JF=1,2*KFIELD
    IF(LDIO) THEN
      PBUF(JF,JGL )= PAIA(JF,JGL)+PSIA(JF,JGL)
      PBUF(JF,IGLS)=-PAIA(JF,JGL)+PSIA(JF,JGL)
    ELSEIF (.NOT.LMESSP) THEN
      PGPB(KSTAB(JGL)+IOFF+JF) = PAIA(JF,JGL)+PSIA(JF,JGL)
      PGPB(KSTAB(IGLS)+IOFF+JF)=-PAIA(JF,JGL)+PSIA(JF,JGL)
    ELSE
      PGPB(ISTAN+JF)= PAIA(JF,JGL)+PSIA(JF,JGL)
      PGPB(ISTAS+JF)=-PAIA(JF,JGL)+PSIA(JF,JGL)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI2BAD
