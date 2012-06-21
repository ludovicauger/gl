SUBROUTINE TRANSDIR_WAVELETAD (KSCALE, PGP, PSPA3, PSPA2)

!**** *TRANSDIR_WAVELETAD * - Adjoint of direct transforms for wavelet Jb

!     Purpose.  Perform adjoint of direct transforms for wavelet Jb
!     --------

!**   Interface.  CALL TRANSDIR_WAVELETAD
!     ---------- 

!     Explicit arguments : 
!     --------------------

!        KSCALE   (input)    - Wavelet scale. (Note: if KSCALE==0 or
!                              LJBWAVELET==.false. then the standard model
!                              grid resolution is used. Otherwise, the
!                              grid defined by GRID_DEFINITION(KSCALE) is
!                              used.)
!        PGP      (input and output)  - Gridpoint fields
!        PSPA3    (input)  - Spectral fields (arranged as SPA3)
!        PSPA2    (input)  - Spectral fields (arranged as SPA2)

!     Externals.
!     ----------
!     DIR_TRANSAD - adjoint of direct transform (TRANS library)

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

INTEGER_M , INTENT(IN)     :: KSCALE
REAL_B,     INTENT(OUT)    :: PGP(:,:,:)
REAL_B,     INTENT(INOUT)  :: PSPA3(NFLSUR,NSPEC2,NS3D), PSPA2(NSPEC2,NS2D)

! === END OF INTERFACE BLOCK ===

!     Local arrays

REAL_B, ALLOCATABLE :: ZSP(:,:)
INTEGER_M, ALLOCATABLE :: IVSETSC(:)
INTEGER_M, POINTER     :: IMYMS(:), INASM0(:)

!     Local scalars

INTEGER_M :: IGPTOT, IRESOL, IG, JFIE, ISPEC2, JF, IL, IOFF, IOFF_SCALE, &
           & ILEN_SCALE, JMLOC, IM, INUMP, INSMAX

INTERFACE
#include "dir_transad.h"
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
  WRITE (NULOUT,*) 'TRANSDIR_WAVELETAD: BAD DIMENSIONS FOR PGP: ',SHAPE(PGP)
  WRITE (NULOUT,*) '  EXPECTED: ',NPROMA, NFLEVG*SUM(NVA3D)+SUM(NVA2D), &
                  & (IGPTOT+NPROMA-1)/NPROMA, ' FOR SCALE ',KSCALE
  CALL ABOR1 ('TRANSDIR_WAVELETAD: BAD DIMENSIONS FOR PGP')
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

!     Extract spectral components from PSPA3 and PSPA2 into ZSP
!     NB: This assumes that the wavenumbers are distributed in the
!     same way for all scales!

IF (INUMP > NUMP) THEN
  WRITE (NULOUT,*) 'transdir_waveletad: wavenumber distribution differs: '
  WRITE (NULOUT,*) 'scale=',KSCALE,' INUMP=',INUMP,' model NUMP=',NUMP
  CALL ABOR1 ('transdir_waveletad: wavenumber distribution differs: NUMP')
ENDIF

IL=0
DO JF=1,NS3D
  IF(NVA3D(JF) == 1)THEN
    DO JMLOC=1,INUMP
      IF (IMYMS(JMLOC) /= MYMS(JMLOC)) THEN
        WRITE (NULOUT,*) 'transdir_waveletad: wavenumber distribution problem '
        WRITE (NULOUT,*) 'scale=',KSCALE,' JMLOC=',JMLOC,' IMYMS=',IMYMS(:)
        WRITE (NULOUT,*) 'model MYMS array=',MYMS(:)
        CALL ABOR1 ('transdir_waveletad: wavenumber distribution problem: MYMS')
      ENDIF

      IM         = IMYMS(JMLOC)
      IOFF_SCALE = INASM0(IM)-1
      ILEN_SCALE = (INSMAX-IM)*2 + 2
      IOFF       = NASM0(IM)-1

      ZSP(IL+1:IL+NFLEVL,IOFF_SCALE+1:IOFF_SCALE+ILEN_SCALE) = &
                                      & PSPA3(:,IOFF+1:IOFF+ILEN_SCALE,JF)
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

        ZSP(IL+1,IOFF_SCALE+1:IOFF_SCALE+ILEN_SCALE) = &
                              & PSPA2(IOFF+1:IOFF+ILEN_SCALE,JF)
      ENDDO
      IL=IL+1
    ENDIF
  ENDIF
ENDDO

!     Transform to grid space

PGP(:,:,:) = 0.0_JPRB
CALL DIR_TRANSAD (PSPSCALAR=ZSP(:,:), PGP=PGP(:,:,:), KRESOL=IRESOL, &
                & KPROMA=NPROMA, KVSETSC=IVSETSC(:))

DEALLOCATE (ZSP)
DEALLOCATE (IVSETSC)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TRANSDIR_WAVELETAD
