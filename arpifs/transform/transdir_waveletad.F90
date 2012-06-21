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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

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

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGP(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPA2(NSPEC2,NS2D) 
! === END OF INTERFACE BLOCK ===


REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC(:)
INTEGER(KIND=JPIM), POINTER     :: IMYMS(:), INASM0(:)


INTEGER(KIND=JPIM) :: IGPTOT, IRESOL, IG, JFIE, ISPEC2, JF, IL, IOFF, IOFF_SCALE, &
 & ILEN_SCALE, JMLOC, IM, INUMP, INSMAX, IBLOCKSL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "dir_transad.h"
END INTERFACE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     Get the grid definition

IF (LHOOK) CALL DR_HOOK('TRANSDIR_WAVELETAD',0,ZHOOK_HANDLE)
IF (KSCALE==0 .OR. .NOT.LJBWAVELET) THEN
  IGPTOT = NGPTOT 
  IRESOL = 1
  ISPEC2 = NSPEC2
  INSMAX = NSMAX
  INUMP  = NUMP
  IBLOCKSL = (NGPTOT+NPROMA-1)/NPROMA
  IMYMS  => MYMS
  INASM0 => NASM0
ELSE
  IGPTOT = GRID_DEFINITION(KSCALE)%NGPTOT
  IRESOL = GRID_DEFINITION(KSCALE)%NRESOL_ID
  ISPEC2 = GRID_DEFINITION(KSCALE)%NSPEC2
  INSMAX = GRID_DEFINITION(KSCALE)%NSMAX
  INUMP  = GRID_DEFINITION(KSCALE)%NUMP
  IBLOCKSL = GRID_DEFINITION(KSCALE)%NBLOCKSL
  IMYMS  => GRID_DEFINITION(KSCALE)%MYMS
  INASM0 => GRID_DEFINITION(KSCALE)%NASM0
ENDIF

!     Check the dimensions of PGP

IF (  SIZE(PGP,1) /= NPROMA .OR. &
   & SIZE(PGP,2) /= NFLEVG*NVA3D+NVA2D .OR. &
   & SIZE(PGP,3) /= IBLOCKSL) THEN  
  WRITE (NULOUT,*) 'TRANSDIR_WAVELETAD: BAD DIMENSIONS FOR PGP: ',SHAPE(PGP)
  WRITE (NULOUT,*) '  EXPECTED: ',NPROMA, NFLEVG*NVA3D+NVA2D, &
   & GRID_DEFINITION(KSCALE)%NBLOCKSL, ' FOR SCALE ',KSCALE  
  CALL ABOR1 ('TRANSDIR_WAVELETAD: BAD DIMENSIONS FOR PGP')
ENDIF

ALLOCATE (IVSETSC(NFLEVG*NVA3D+NVA2D))
ALLOCATE (ZSP(NFLEVL*NVA3D + NPSP*NVA2D,ISPEC2))

!     Calculate IVSETSC (The distribution over B-sets)

IG=0
DO JFIE=1,NVA3D
  IVSETSC(IG+1:IG+NFLEVG) = NBSETLEV(1:NFLEVG)
  IG=IG+NFLEVG
ENDDO

DO JFIE=1,NVA2D
  IVSETSC(IG+1) = NBSETSP
  IG=IG+1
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
DO JF=1,NVA3D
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
ENDDO

DO JF=1,NVA2D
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
ENDDO

!     Transform to grid space

PGP(:,:,:) = 0.0_JPRB
CALL DIR_TRANSAD (PSPSCALAR=ZSP(:,:), PGP=PGP(:,:,:), KRESOL=IRESOL, &
 & KPROMA=NPROMA, KVSETSC=IVSETSC(:))  

DEALLOCATE (ZSP)
DEALLOCATE (IVSETSC)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSDIR_WAVELETAD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSDIR_WAVELETAD
