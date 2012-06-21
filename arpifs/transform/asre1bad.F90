SUBROUTINE ASRE1BAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
                    &PAOA,PSOA,PGPB,PBUF,KDIM)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGNH    ,NFLTGT   ,&
            &NLEI2    ,NLEI3    ,NSTALB   ,NSTAUB
USE YOMCT0   , ONLY : LMESSP
USE YOMGT0B  , ONLY : NPNTGTB1
USE YOMGEM   , ONLY : NDGLU
USE YOMMP    , ONLY : NPROCL

#ifdef DOC

!**** *ASRE1BAD* - Recombine antisymmetric and symmetric parts (adjoint)

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1BAD(..)

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KSTAB  - start adresses in fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local version of KM
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - fourier buffer
!                              PBUF  - IO buffer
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 96-02-20 L.Isaksen (Support for distributed memory)
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



LOGICAL, INTENT(IN) :: LDIO
INTEGER_M, INTENT(IN) :: KFIELD,KLENB,KLENGPB,KM,KMLOC,KDIM
INTEGER_M, INTENT(IN) :: KSTAB(NSTALB:NSTAUB)
REAL_B, INTENT(OUT)   :: PSOA(KDIM,0:NLEI3)
REAL_B, INTENT(OUT)   :: PAOA(KDIM,0:NLEI3)
REAL_B, INTENT(IN)    :: PGPB(:)
REAL_B, INTENT(IN)    :: PBUF(KLENB,NDGLG)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, IN, IOFF, IPROC, IPROCS, IS, ISL, ISTAN,&
             &ISTAS, JFLD, JGL, JGLS


!     ------------------------------------------------------------------

!*       1.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------
ISL = MAX(NDGNH-NDGLU(KM)+1,1)

!*       1.1      RECOMBINE (NON-MESSAGE PASSING VERSION)

IF (.NOT.LMESSP) THEN
  IOFF = KLENB*KM
  DO JGL=ISL,NDGNH
    IGLS = NDGL+1-JGL
    IN = KSTAB(JGL )+IOFF
    IS = KSTAB(IGLS)+IOFF
    DO JFLD=1,2*KFIELD
      IF (LDIO) THEN
        PAOA(JFLD,JGL) = PBUF(JFLD,JGL )-PBUF(JFLD,IGLS)
        PSOA(JFLD,JGL) = PBUF(JFLD,JGL )+PBUF(JFLD,IGLS)
      ELSE
        PAOA(JFLD,JGL) = PGPB(IN+JFLD)-PGPB(IS+JFLD)
        PSOA(JFLD,JGL) = PGPB(IN+JFLD)+PGPB(IS+JFLD)
      ENDIF
    ENDDO
  ENDDO
ELSE

!*       1.2      RECOMBINE (MESSAGE PASSING VERSION)

  DO JGL=ISL,NDGNH
    IPROC = NPROCL(JGL)
    ISTAN = (KSTAB(IPROC) + NPNTGTB1(KMLOC,JGL))*2*NFLTGT
    JGLS = NDGLG+1-JGL
    IPROCS = NPROCL(JGLS)
    ISTAS = (KSTAB(IPROCS) + NPNTGTB1(KMLOC,JGLS))*2*NFLTGT
    DO JFLD=1,2*KFIELD
      PAOA(JFLD,JGL) = PGPB(ISTAN+JFLD)-PGPB(ISTAS+JFLD)
      PSOA(JFLD,JGL) = PGPB(ISTAN+JFLD)+PGPB(ISTAS+JFLD)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ASRE1BAD
