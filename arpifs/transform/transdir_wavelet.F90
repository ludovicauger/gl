SUBROUTINE TRANSDIR_WAVELET (KSCALE, PGP, PSPA3, PSPA2)

!**** *TRANSDIR_MDL * - Direct transforms for wavelet Jb

!     Purpose.  Perform Direct transforms for wavelet Jb
!     --------

!**   Interface.  CALL TRANSDIR_WAVELET
!     ---------- 

!     Explicit arguments : 
!     --------------------

!        KSCALE   (input)    - Wavelet scale. (Note: if KSCALE==0 or
!                              LJBWAVELET==.false. then the standard model
!                              grid resolution is used. Otherwise, the
!                              grid defined by GRID_DEFINITION(KSCALE) is
!                              used.)
!        PGP      (input)   - Gridpoint fields
!        PSPA3    (output)  - Spectral fields (arranged as SPA3)
!        PSPA2    (output)  - Spectral fields (arranged as SPA2)

!     Externals.
!     ----------
!     DIR_TRANS - direct transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 2001-08-16

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN     , ONLY : NULOUT
USE YOMGEM     , ONLY : NGPTOT
USE YOMDIM     , ONLY : NPROMA, NSPEC2, NFLEVL, NFLEVG, NS3D, NS2D, NFLSUR, &
                      & NUMP, NSMAX
USE YOMLAP     , ONLY : NASM0, MYMS
USE YOMCVA     , ONLY : NVA3D, NVA2D
USE YOMMP      , ONLY : NBSETLEV, NBSETSP, MYSETV, NPSP
USE YOMWAVELET , ONLY : LJBWAVELET, GRID_DEFINITION

IMPLICIT NONE

!     Arguments

INTEGER_M , INTENT(IN)  :: KSCALE
REAL_B,     INTENT(IN)  :: PGP(:,:,:)
REAL_B,     INTENT(OUT) :: PSPA3(NFLSUR,NSPEC2,NS3D), PSPA2(NSPEC2,NS2D)

! === END OF INTERFACE BLOCK ===

!     Local arrays

REAL_B, ALLOCATABLE :: ZSP(:,:)
INTEGER_M, ALLOCATABLE :: IVSETSC(:)
INTEGER_M, POINTER     :: IMYMS(:), INASM0(:)

!     Local scalars

INTEGER_M :: IGPTOT, IRESOL, IG, JFIE, ISPEC2, JF, IL, IOFF, IOFF_SCALE, &
           & ILEN, ILEN_SCALE, JMLOC, IM, INUMP, INSMAX

INTERFACE
#include "dir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!     Get the grid definition

IF (KSCALE==0 .OR. .NOT.LJBWAVELET) THEN
  IGPTOT = NGPTOT 
  IRESOL = 1
  ISPEC2 = NSPEC2
  INSMAX = NSMAX
  INUMP  = NUMP
  IMYMS  => MYMS
  INASM0 => NASM0
ELSE
  IGPTOT = GRID_DEFINITION(KSCALE)%NGPTOT
  IRESOL = GRID_DEFINITION(KSCALE)%NRESOL_ID
  ISPEC2 = GRID_DEFINITION(KSCALE)%NSPEC2
  INSMAX = GRID_DEFINITION(KSCALE)%NSMAX
  INUMP  = GRID_DEFINITION(KSCALE)%NUMP
  IMYMS  => GRID_DEFINITION(KSCALE)%MYMS
  INASM0 => GRID_DEFINITION(KSCALE)%NASM0
ENDIF

!     Check the dimensions of PGP

IF (  SIZE(PGP,1) /= NPROMA .OR. &
    & SIZE(PGP,2) /= NFLEVG*SUM(NVA3D)+SUM(NVA2D) .OR. &
    & SIZE(PGP,3) /= (IGPTOT+NPROMA-1)/NPROMA) THEN
  WRITE (NULOUT,*) 'TRANSDIR_WAVELET: BAD DIMENSIONS FOR PGP: ',SHAPE(PGP)
  WRITE (NULOUT,*) '  EXPECTED: ',NPROMA, NFLEVG*SUM(NVA3D)+SUM(NVA2D), &
                  & (IGPTOT+NPROMA-1)/NPROMA, ' FOR SCALE ',KSCALE
  CALL ABOR1 ('TRANSDIR_WAVELET: BAD DIMENSIONS FOR PGP')
ENDIF

ALLOCATE (IVSETSC(NFLEVG*SUM(NVA3D)+SUM(NVA2D)))
ALLOCATE (ZSP(NFLEVL*SUM(NVA3D) + NPSP*SUM(NVA2D),ISPEC2))

!     Calculate IVSETSC (The distribution over B-sets)

IG=0
DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1)THEN
    IVSETSC(IG+1:IG+NFLEVG) = NBSETLEV(1:NFLEVG)
    IG=IG+NFLEVG
  ENDIF
ENDDO

DO JFIE=1,NS2D
  IF (NVA2D(JFIE) == 1) THEN
    IVSETSC(IG+1) = NBSETSP
    IG=IG+1
  ENDIF
ENDDO

!     Transform from grid space

CALL DIR_TRANS (PSPSCALAR=ZSP(:,:), PGP=PGP(:,:,:), KRESOL=IRESOL, &
              & KPROMA=NPROMA, KVSETSC=IVSETSC(:))

!     Extract spectral components from ZSP and store in PSPA3 and PSPA2
!     NB: This assumes that the wavenumbers are distributed in the
!     same way for all scales!

IF (INUMP > NUMP) THEN
  WRITE (NULOUT,*) 'transdir_wavelet: wavenumber distribution problem'
  WRITE (NULOUT,*) 'scale=',KSCALE,' INUMP=',INUMP,' model NUMP=',NUMP
  CALL ABOR1 ('transdir_wavelet: wavenumber distribution problem: NUMP')
ENDIF

IL=0
DO JF=1,NS3D
  IF(NVA3D(JF) == 1)THEN
    DO JMLOC=1,INUMP
      IF (IMYMS(JMLOC) /= MYMS(JMLOC)) THEN
        WRITE (NULOUT,*) 'transdir_wavelet: wavenumber distribution problem '
        WRITE (NULOUT,*) 'scale=',KSCALE,' JMLOC=',JMLOC,' IMYMS=',IMYMS(:)
        WRITE (NULOUT,*) 'model MYMS array=',MYMS(:)
        CALL ABOR1 ('transdir_wavelet: wavenumber distribution problem: MYMS')
      ENDIF

      IM         = IMYMS(JMLOC)
      IOFF_SCALE = INASM0(IM)-1
      ILEN_SCALE = (INSMAX-IM)*2 + 2
      IOFF       = NASM0(IM)-1
      ILEN       = (NSMAX-IM)*2 + 2

      PSPA3(:,IOFF+1:IOFF+ILEN_SCALE,JF) = &
                & ZSP(IL+1:IL+NFLEVL,IOFF_SCALE+1:IOFF_SCALE+ILEN_SCALE)
      PSPA3(:,IOFF+ILEN_SCALE+1:IOFF+ILEN,JF) = 0.0_JPRB
    ENDDO
    DO JMLOC=INUMP+1,NUMP
      IM         = MYMS(JMLOC)
      IOFF       = NASM0(IM)-1
      ILEN       = (NSMAX-IM)*2 + 2
      PSPA3(:,IOFF+1:IOFF+ILEN,JF) = 0.0_JPRB
    ENDDO
    IL=IL+NFLEVL
  ENDIF
ENDDO

DO JF=1,NS2D
  IF (NVA2D(JF) == 1) THEN
    IF (NBSETSP == MYSETV) THEN
      DO JMLOC=1,INUMP
        IM         = IMYMS(JMLOC)
        IOFF_SCALE = INASM0(IM)-1
        ILEN_SCALE = (INSMAX-IM)*2 + 2
        IOFF       = NASM0(IM)-1
        ILEN       = (NSMAX-IM)*2 + 2

        PSPA2(IOFF+1:IOFF+ILEN_SCALE,JF) = &
               & ZSP(IL+1,IOFF_SCALE+1:IOFF_SCALE+ILEN_SCALE)
        PSPA2(IOFF+ILEN_SCALE+1:IOFF+ILEN,JF) = 0.0_JPRB
      ENDDO
      DO JMLOC=INUMP+1,NUMP
        IM         = MYMS(JMLOC)
        IOFF       = NASM0(IM)-1
        ILEN       = (NSMAX-IM)*2 + 2
        PSPA2(IOFF+1:IOFF+ILEN,JF) = 0.0_JPRB
      ENDDO
      IL=IL+1
    ENDIF
  ENDIF
ENDDO

DEALLOCATE (ZSP)
DEALLOCATE (IVSETSC)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TRANSDIR_WAVELET
