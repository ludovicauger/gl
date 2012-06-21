SUBROUTINE EASREB(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,PFFT,KSTART,KDIM,PGPB,PBUF)

!**** *EASREB* - Interface between the Fourier buffers and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT

!**   Interface.
!     ----------
!     *CALL* *EASREB(...)*

!        Explicit arguments :
!        -------------------
!                              KSTAB   - start addresses in Fourier buffer
!                              KLENB   - first dimension of I/O buffer
!                              KLENGPB - length of Fourier buffer
!                              PGPB    - Fourier space buffer
!                              PFFT    - temporary working array of the
!                                           meridional FFT
!                              KM      - zonal wavenumber

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-29
!        Checked  : 95-06-07  F90-LD
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                             according to Arpege.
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
!VJ      INTEGER KSTAB(NDGSAL:NDGENL)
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
        PGPB(KSTAB(JGL)+IOFF+JFLD)=PFFT(KSTART-1+JFLD,JGL)
      ENDDO
    ENDDO
  ELSE
    DO JGL   =1,NDGLG
      DO JFLD  =1,2*KFIELD
        PBUF(JFLD,JGL)=PFFT(KSTART-1+JFLD,JGL)
      ENDDO
    ENDDO
  ENDIF

ELSE   ! MESSAGE PASSING VERSION

  DO JFLD  =1,2*KFIELD
    DO JGL=1,NDGLG
      IPROC=NPROCL(JGL)
      ISTAN=(KSTAB(IPROC)+NPNTGTB1(KMLOC,JGL))*2*KFIELD
      PGPB(ISTAN+JFLD)=PFFT(KSTART-1+JFLD,JGL)
    ENDDO
  ENDDO

ENDIF   ! MESSAGE PASSING VERSION


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EASREB
