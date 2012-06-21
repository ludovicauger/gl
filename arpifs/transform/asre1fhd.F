      SUBROUTINE ASRE1FHD(LDIO,KFIELD,KFLD2,KSTAB,KLENB,KLENGPB,KM,
     & KMLOC,PAOA,PSOA,PGPB,PBUF)

      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NFLEVL   ,NLEI3    ,
     &            NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NDGLU
      USE YOMGT0B  , ONLY : NPNTGTB1
      USE YOMMP    , ONLY : NPROCL   ,NPSP

#ifdef DOC

!**** *ASRE1FHD* - Recombine antisymmetric and symmetric parts,
!                  perform horizontal diffusion in Fourier space


!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays, perform horizontal diffusion in Fourier space 
!        and update the correct parts of the state  variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1FHD(..)

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KFLD2 - maximal number of fields 
!                              KSTAB  - start adresses in Fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local version of KM
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - Fourier buffer
!                              PBUF  - IO buffer
!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   FGPHD, BRPTOBL
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Mikhail TOLSTYKH (recombination derived from ASRE1B)

!     Modifications.
!     --------------
!        Original : 24-10-96

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      REAL PSOA(0:NLEI3,2*KFIELD),      PAOA(0:NLEI3,2*KFIELD)
      REAL PGPB(:)
      REAL PBUF(KLENB,NDGLG)
      INTEGER KSTAB(NSTALB:NSTAUB)

! === END OF INTERFACE BLOCK ===
      INTERFACE
#include "fgphd.h"
      END INTERFACE
! local:
      REAL ZFBUF(0:NDGLG+1,2*KFLD2)

!     ------------------------------------------------------------------

      ISL=MAX(NDGNH-NDGLU(KM)+1,1)

!*     1. RECOMBINATION  OF SYMMETRIC AND ANTiSYMMETRIC PARTS.

      IF (.NOT.LMESSP) THEN
        DO JGL = ISL, NDGNH
          IGLS = NDGLG+1-JGL
!OCL       NOVREC
          DO JFLD = 1, 2*KFIELD
            ZFBUF(JGL,JFLD) =  PAOA(JGL,JFLD) + PSOA(JGL,JFLD)
            ZFBUF(IGLS,JFLD) = PSOA(JGL,JFLD) - PAOA(JGL,JFLD)
          ENDDO
        ENDDO
      ELSE
        ISTSP = 8*NFLEVL+1
        IF (NPSP.EQ.1) THEN
          ISH = 0
        ELSE
          ISH = 2 
        ENDIF         
        DO JGL = ISL, NDGNH
          IGLS = NDGLG+1-JGL
!OCL       NOVREC
          DO JFLD = 1, ISTSP-1
            ZFBUF(JGL,JFLD) =  PAOA(JGL,JFLD) + PSOA(JGL,JFLD)
            ZFBUF(IGLS,JFLD) = PSOA(JGL,JFLD) - PAOA(JGL,JFLD)
          ENDDO
!OCL       NOVREC
          DO JFLD = ISTSP, 2*KFIELD
            ZFBUF(JGL,JFLD+ISH) =  PAOA(JGL,JFLD) + PSOA(JGL,JFLD)
            ZFBUF(IGLS,JFLD+ISH) = PSOA(JGL,JFLD) - PAOA(JGL,JFLD)
          ENDDO
        ENDDO
        ILEN = 2*(NDGLG+2)
!       get pressure  for processors with NPSP=0
        CALL BRPTOBL(ILEN,ZFBUF(0,ISTSP))
      ENDIF

!*     2.  Perform horizontal diffusion in Fourier space  

      CALL FGPHD(KFIELD,KFLD2,KM,ZFBUF)

!*     3.  Update arrays

      IF (.NOT.LMESSP) THEN
        IOFF = KLENB*KM
        DO JGL = ISL,NDGNH
          IGLS = NDGLG+1-JGL
          IN = KSTAB(JGL )+IOFF
          IS = KSTAB(IGLS)+IOFF
!OCL       NOVREC
          DO JFLD = 1, 2*KFIELD
            IF (LDIO) THEN
              PBUF(JFLD,JGL ) = ZFBUF(JGL,JFLD)
              PBUF(JFLD,IGLS) = ZFBUF(IGLS,JFLD)
            ELSE
              PGPB(IN+JFLD) = ZFBUF(JGL,JFLD)
              PGPB(IS+JFLD) = ZFBUF(IGLS,JFLD)
            ENDIF
          ENDDO
        ENDDO

!*      UPDATE ARRAYS (MESSAGE PASSING VERSION)

      ELSE
        DO JGL = ISL, NDGNH
          IPROC = NPROCL(JGL)
          ISTAN = (KSTAB(IPROC) + NPNTGTB1(KMLOC,JGL))*2*KFIELD
          JGLS = NDGLG+1-JGL
          IPROCS = NPROCL(JGLS)
          ISTAS = (KSTAB(IPROCS) + NPNTGTB1(KMLOC,JGLS))*2*KFIELD
!OCL       NOVREC
          DO JFLD = 1, ISTSP-1
            PGPB(ISTAN+JFLD) = ZFBUF(JGL,JFLD)
            PGPB(ISTAS+JFLD) = ZFBUF(JGLS,JFLD) 
          ENDDO
!OCL       NOVREC
          DO JFLD = ISTSP, 2*KFIELD
            PGPB(ISTAN+JFLD) = ZFBUF(JGL,JFLD+ISH)
            PGPB(ISTAS+JFLD) = ZFBUF(JGLS,JFLD+ISH) 
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ASRE1FHD

