SUBROUTINE EASREBAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,PFFT,KSTART,KDIM,PGPB,PBUF)

!**** *EASREBAD* - Interface between the Fourier buffers and the temporary
!                         working array of FFT - adjoint
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT

!**   Interface.
!     ----------
!     *CALL* *EASREBAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,PFFT,PGPB,PBUF)

!        Explicit arguments :
!        -------------------
!                              LDIO    - IO scheme or not
!                              KFIELD  - number of fields
!                              KSTAB   - start addresses in Fourier buffer
!                              KLENB   - first dimension of I/O buffer
!                              KLENGPB - length of Fourier buffer
!                              KM      - zonal wavenumber
!                              PFFT    - temporary working array of the
!                                           meridional FFT
!                              PGPB    - Fourier space buffer
!                              PBUF    - IO buffer

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EASRE)

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG
USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NPROCL
USE YOMGT0B  , ONLY : NPNTGTB1
USE YEMDIM   , ONLY : NDGLSUR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KLENB
INTEGER_M :: KLENGPB
INTEGER_M :: KSTART,KDIM,KM
INTEGER_M :: KMLOC

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO




REAL_B :: PGPB(:)
REAL_B :: PFFT(KDIM,NDGLSUR)
REAL_B :: PBUF(KLENB,NDGLG)
INTEGER_M :: KSTAB(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOFF, IPROC, ISTAN, JFLD, JGL


!     ------------------------------------------------------------------
!*       1.    INTERFACE BETWEEN THE WORKING ARRAY AND THE FOURIER BUFFER
!              ----------------------------------------------------------

IF (.NOT.LMESSP) THEN   ! NOT MESSAGE PASSING VERSION

  IF (.NOT.LDIO) THEN
    IOFF=KLENB*KM
    DO JGL   =1,NDGLG
      DO JFLD  =1,2*KFIELD
        PFFT(KSTART-1+JFLD,JGL)= PGPB(KSTAB(JGL)+IOFF+JFLD)
      ENDDO
    ENDDO
  ELSE
    DO JGL   =1,NDGLG
      DO JFLD  =1,2*KFIELD
        PFFT(KSTART-1+JFLD,JGL)= PBUF(JFLD,JGL)
      ENDDO
    ENDDO
  ENDIF

ELSE   ! MESSAGE PASSING VERSION

  DO JFLD  =1,2*KFIELD
    DO JGL=1,NDGLG
      IPROC=NPROCL(JGL)
      ISTAN=(KSTAB(IPROC)+NPNTGTB1(KMLOC,JGL))*2*KFIELD
      PFFT(KSTART-1+JFLD,JGL)=PGPB(ISTAN+JFLD)
    ENDDO
  ENDDO

ENDIF   ! MESSAGE PASSING VERSION

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EASREBAD
