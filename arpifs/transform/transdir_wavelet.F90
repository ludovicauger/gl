SUBROUTINE TRANSDIR_WAVELET (KSCALE, PSPA3JB, PSPA2JB, PGP3, PGP2)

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
!        PSPA3JB    (output)  - Spectral fields (arranged as SPA3JB)
!        PSPA2JB    (output)  - Spectral fields (arranged as SPA2JB)
!        PGP3       (input)   - Gridpoint fields corresponding to PSPA3JB
!        PGP2       (input)   - Gridpoint fields corresponding to PSPA2JB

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher 15-Feb-2013 CVA_DATA

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NPROMA, NSPEC2, NUMP, NSMAX  
USE YOMDIMV  , ONLY : NFLEVL, NFLEVG, NFLSUR
USE YOMLAP   , ONLY : YRLAP
USE YOMCVA   , ONLY : CVA_DATA
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : NBSETLEV, NBSETSP, NPSP
USE YOMJG    , ONLY : JB_STRUCT

IMPLICIT NONE

!     Arguments

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP3(:,:,:), PGP2(:,:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA3JB(NFLSUR,NSPEC2,CVA_DATA%NVA3D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA2JB(NSPEC2,CVA_DATA%NVA2D) 
! === END OF INTERFACE BLOCK ===


REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:,:), ZGP(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IVSETSC(:)
INTEGER(KIND=JPIM), POINTER     :: IMYMS(:), INASM0(:)


INTEGER(KIND=JPIM) :: IGPTOT, IRESOL, IG, JFIE, ISPEC2, JF, IL, IOFF, IOFF_SCALE, &
 & ILEN, ILEN_SCALE, JMLOC, IM, INUMP, INSMAX, IBLOCKSL, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "dir_trans.h"
END INTERFACE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     Get the grid definition

IF (LHOOK) CALL DR_HOOK('TRANSDIR_WAVELET',0,ZHOOK_HANDLE)
IF (KSCALE==0 .OR. .NOT.JB_STRUCT%WJBCONF%LJBWAVELET) THEN
  IGPTOT = NGPTOT 
  IRESOL = 1
  ISPEC2 = NSPEC2
  INSMAX = NSMAX
  INUMP  = NUMP
  IBLOCKSL = (NGPTOT+NPROMA-1)/NPROMA
  IMYMS  => YRLAP%MYMS
  INASM0 => YRLAP%NASM0
ELSE
  IGPTOT = JB_STRUCT%GRID_DEFINITION(KSCALE)%NGPTOT
  IRESOL = JB_STRUCT%GRID_DEFINITION(KSCALE)%NRESOL_ID
  ISPEC2 = JB_STRUCT%GRID_DEFINITION(KSCALE)%NSPEC2
  INSMAX = JB_STRUCT%GRID_DEFINITION(KSCALE)%NSMAX
  INUMP  = JB_STRUCT%GRID_DEFINITION(KSCALE)%NUMP
  IBLOCKSL = JB_STRUCT%GRID_DEFINITION(KSCALE)%NBLOCKSL
  IMYMS  => JB_STRUCT%GRID_DEFINITION(KSCALE)%MYMS
  INASM0 => JB_STRUCT%GRID_DEFINITION(KSCALE)%NASM0
ENDIF

!     Check the dimensions of PGP

IF (  SIZE(PGP3,1) /= NPROMA .OR. &
   & SIZE(PGP3,2) /= NFLEVG*CVA_DATA%NVA3D .OR. &
   & SIZE(PGP3,3) /= IBLOCKSL) THEN  
  WRITE (NULOUT,*) 'TRANSDIR_WAVELET: BAD DIMENSIONS FOR PGP3: ',SHAPE(PGP3)
  WRITE (NULOUT,*) '  EXPECTED: ',NPROMA, NFLEVG*CVA_DATA%NVA3D, &
   & JB_STRUCT%GRID_DEFINITION(KSCALE)%NBLOCKSL, ' FOR SCALE ',KSCALE  
  CALL ABOR1 ('TRANSDIR_WAVELET: BAD DIMENSIONS FOR PGP3')
ENDIF

IF (  SIZE(PGP2,1) /= NPROMA .OR. &
   & SIZE(PGP2,2) /= CVA_DATA%NVA2D .OR. &
   & SIZE(PGP2,3) /= IBLOCKSL) THEN  
  WRITE (NULOUT,*) 'TRANSDIR_WAVELET: BAD DIMENSIONS FOR PGP2: ',SHAPE(PGP2)
  WRITE (NULOUT,*) '  EXPECTED: ',NPROMA, CVA_DATA%NVA2D, &
   & JB_STRUCT%GRID_DEFINITION(KSCALE)%NBLOCKSL, ' FOR SCALE ',KSCALE  
  CALL ABOR1 ('TRANSDIR_WAVELET: BAD DIMENSIONS FOR PGP2')
ENDIF

ALLOCATE (IVSETSC(NFLEVG*CVA_DATA%NVA3D+CVA_DATA%NVA2D))
ALLOCATE (ZSP(NFLEVL*CVA_DATA%NVA3D + NPSP*CVA_DATA%NVA2D,ISPEC2))
ALLOCATE (ZGP(NPROMA,NFLEVG*CVA_DATA%NVA3D+CVA_DATA%NVA2D,IBLOCKSL))

!     Calculate IVSETSC (The distribution over B-sets)

IG=0
DO JFIE=1,CVA_DATA%NVA3D
  IVSETSC(IG+1:IG+NFLEVG) = NBSETLEV(1:NFLEVG)
  IG=IG+NFLEVG
ENDDO

DO JFIE=1,CVA_DATA%NVA2D
  IVSETSC(IG+1) = NBSETSP
  IG=IG+1
ENDDO

!     Copy from input arrays into ZGP

CALL GSTATS(1450,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J) 
DO J=1,NFLEVG*CVA_DATA%NVA3D
  ZGP(:,J,:) = PGP3(:,J,:)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1450,1)
ZGP(:,NFLEVG*CVA_DATA%NVA3D+1:NFLEVG*CVA_DATA%NVA3D+CVA_DATA%NVA2D,:) = PGP2(:,1:CVA_DATA%NVA2D,:)


!     Transform from grid space

CALL DIR_TRANS (PSPSCALAR=ZSP(:,:), PGP=ZGP(:,:,:), KRESOL=IRESOL, &
 & KPROMA=NPROMA, KVSETSC=IVSETSC(:))  

!     Extract spectral components from ZSP and store in PSPA3JB and PSPA2JB
!     NB: This assumes that the wavenumbers are distributed in the
!     same way for all scales!

IF (INUMP > NUMP) THEN
  WRITE (NULOUT,*) 'transdir_wavelet: wavenumber distribution problem'
  WRITE (NULOUT,*) 'scale=',KSCALE,' INUMP=',INUMP,' model NUMP=',NUMP
  CALL ABOR1 ('transdir_wavelet: wavenumber distribution problem: NUMP')
ENDIF

CALL GSTATS(1450,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JMLOC,IL,JF,IM,IOFF_SCALE,ILEN_SCALE,IOFF,ILEN)
DO JMLOC=1,INUMP
  IF (IMYMS(JMLOC) /= YRLAP%MYMS(JMLOC)) THEN
    WRITE (NULOUT,*) 'transdir_wavelet: wavenumber distribution problem '
    WRITE (NULOUT,*) 'scale=',KSCALE,' JMLOC=',JMLOC,' IMYMS=',IMYMS(:)
    WRITE (NULOUT,*) 'model MYMS array=',YRLAP%MYMS(:)
    CALL ABOR1 ('transdir_wavelet: wavenumber distribution problem: MYMS')
  ENDIF

  IL=0
  DO JF=1,CVA_DATA%NVA3D
    IM         = IMYMS(JMLOC)
    IOFF_SCALE = INASM0(IM)-1
    ILEN_SCALE = (INSMAX-IM)*2 + 2
    IOFF       = YRLAP%NASM0(IM)-1
    ILEN       = (NSMAX-IM)*2 + 2

    PSPA3JB(:,IOFF+1:IOFF+ILEN_SCALE,JF) = &
     & ZSP(IL+1:IL+NFLEVL,IOFF_SCALE+1:IOFF_SCALE+ILEN_SCALE)  
    PSPA3JB(:,IOFF+ILEN_SCALE+1:IOFF+ILEN,JF) = 0.0_JPRB
    IL=IL+NFLEVL
  ENDDO
  IF (NBSETSP == MYSETV) THEN
    DO JF=1,CVA_DATA%NVA2D
      IM         = IMYMS(JMLOC)
      IOFF_SCALE = INASM0(IM)-1
      ILEN_SCALE = (INSMAX-IM)*2 + 2
      IOFF       = YRLAP%NASM0(IM)-1
      ILEN       = (NSMAX-IM)*2 + 2
      PSPA2JB(IOFF+1:IOFF+ILEN_SCALE,JF) = &
       & ZSP(IL+1,IOFF_SCALE+1:IOFF_SCALE+ILEN_SCALE)  
      PSPA2JB(IOFF+ILEN_SCALE+1:IOFF+ILEN,JF) = 0.0_JPRB
      IL=IL+1
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JMLOC,JF,IM,IOFF,ILEN)
DO JMLOC=INUMP+1,NUMP
  DO JF=1,CVA_DATA%NVA3D
    IM         = YRLAP%MYMS(JMLOC)
    IOFF       = YRLAP%NASM0(IM)-1
    ILEN       = (NSMAX-IM)*2 + 2
    PSPA3JB(:,IOFF+1:IOFF+ILEN,JF) = 0.0_JPRB
  ENDDO
  IF (NBSETSP == MYSETV) THEN
    DO JF=1,CVA_DATA%NVA2D
      IM         = YRLAP%MYMS(JMLOC)
      IOFF       = YRLAP%NASM0(IM)-1
      ILEN       = (NSMAX-IM)*2 + 2
      PSPA2JB(IOFF+1:IOFF+ILEN,JF) = 0.0_JPRB
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1450,1)


DEALLOCATE (ZGP)
DEALLOCATE (ZSP)
DEALLOCATE (IVSETSC)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSDIR_WAVELET',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSDIR_WAVELET
