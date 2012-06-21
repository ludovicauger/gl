SUBROUTINE TRANSDIR_FP(PGP)

!**** *TRANSDIR_FP * - Direct transforms for Full-Pos

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

!        Called by TRANSDIRH


!     Externals.
!     ----------
!     DIR_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*


!     Modifications.
!     --------------
!        Original : 00-10-25
!    R. El Khatib : 01-03-28 More appropriate ordering
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMFPSP  , ONLY : SPBFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMCT0   , ONLY : NPRTRV
USE YOMFPDIM , ONLY : NFPSCA   ,NFPVEC   ,NFPSCAG  ,NFPVECG
USE YOMMP    , ONLY : MYSETV

IMPLICIT NONE



REAL_B :: PGP(:,:,:)

! === END OF INTERFACE BLOCK ===

INTEGER_M :: J, JF, INC, JLEV, IJ, IPSCA, IPVEC

REAL_B :: ZSPSCA(NFPSCA,NSPEC2), ZSPVOR(NFPVEC,NSPEC2), ZSPDIV(NFPVEC,NSPEC2)

INTEGER_M :: IVSETSC(NFPSCAG), IVSETVD(NFPVECG)

INTEGER_M :: IVOR     ! last pointer of vorticity fields in ZSPVOR
INTEGER_M :: IDIV     ! last pointer of divergence fields in ZSPDIV
INTEGER_M :: ISCA     ! last pointer of scalar fields in ZSPSCA
INTEGER_M :: ISPB     ! last pointer of divergence fields in SPBFP

INTERFACE
#include "dir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!    2. Setups

IF (NPRTRV == 1) THEN
  IVSETSC(:)=1
  IVSETVD(:)=1
ELSE
  IPSCA=0
  IPVEC=0
  DO J=1,NFPOSDYN
    IJ=NFPTRDYN(J)
    IF (QFPTYPE%IFIT(IJ) == 1) THEN
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        IF (QFPTYPE%ILED(IJ) == 0) THEN
          DO JF=1,QFPTYPE%ISKP(IJ)
            IPSCA=IPSCA+1
            IVSETSC(IPSCA)=QFPTYPE%ISET(JLEV,IJ)
          ENDDO
        ELSEIF(QFPTYPE%ILED(IJ) == 1) THEN
!         Single "U" => treated implicitly with V
          CYCLE
        ELSEIF(QFPTYPE%ILED(IJ) < 0) THEN
!         Single "V" => U is treated implicitly
          DO JF=1,QFPTYPE%ISKP(IJ)
            IPVEC=IPVEC+1
            IVSETVD(IPVEC)=QFPTYPE%ISET(JLEV,IJ)
          ENDDO
        ELSEIF((QFPTYPE%ILED(IJ)==2).OR.(QFPTYPE%ILED(IJ)==3)) THEN
!         Pair (U,V)
          DO JF=1,QFPTYPE%ISKP(IJ),2
            IPVEC=IPVEC+1
            IVSETVD(IPVEC)=QFPTYPE%ISET(JLEV,IJ)
          ENDDO
        ENDIF 
      ENDDO
    ENDIF     
  ENDDO 
  IF (IPSCA /= NFPSCAG) CALL ABOR1('TRANSDIR_FP : INTERNAL ERROR IPSCA')
  IF (IPVEC /= NFPVECG) CALL ABOR1('TRANSDIR_FP : INTERNAL ERROR IPVEC')
ENDIF

!    3. Spectral transforms

IF (NFPSCAG > 0 .AND. NFPVECG > 0) THEN
  CALL DIR_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),PSPSCALAR=ZSPSCA(:,:),&
   &KPROMA=NPROMA,KVSETUV=IVSETVD(:),KVSETSC=IVSETSC(:),PGP=PGP(:,:,:))
ELSEIF (NFPSCAG > 0 ) THEN
  CALL DIR_TRANS(PSPSCALAR=ZSPSCA(:,:),KPROMA=NPROMA,KVSETSC=IVSETSC(:),&
   &PGP=PGP(:,:,:))
ELSEIF (NFPVECG > 0) THEN
  CALL DIR_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),KPROMA=NPROMA,&
   &KVSETUV=IVSETVD(:),PGP=PGP(:,:,:))
ENDIF

!    4. Transfer to the post-processing spectral arrays

IVOR=1
IDIV=1
ISCA=1
ISPB=1
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  IF (QFPTYPE%IFIT(IJ) == 1) THEN
    IF (QFPTYPE%ILED(IJ) == 0) THEN
!     Scalar
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          DO JF=1,INC
            SPBFP(ISPB:ISPB,:)=ZSPSCA(ISCA:ISCA,:)
            ISPB=ISPB+1
          ENDDO
          ISCA=ISCA+1
        ENDIF
      ENDDO
    ELSEIF(QFPTYPE%ILED(IJ) < 0) THEN
!     Single "U/V" as vorticity/divergence
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          DO JF=1,INC 
            SPBFP(ISPB:ISPB,:)=ZSPVOR(IVOR:IVOR,:)
            ISPB=ISPB+1
          ENDDO
          IVOR=IVOR+1
        ENDIF
      ENDDO
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          DO JF=1,INC
            SPBFP(ISPB:ISPB,:)=ZSPDIV(IDIV:IDIV,:)
            ISPB=ISPB+1
          ENDDO 
          IDIV=IDIV+1
        ENDIF
      ENDDO
    ELSEIF(QFPTYPE%ILED(IJ)==2) THEN
!     Pair (Vor,Div) => select Vor
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          DO JF=1,INC
            SPBFP(ISPB:ISPB,:)=ZSPVOR(IVOR:IVOR,:)
            ISPB=ISPB+1
          ENDDO
          IVOR=IVOR+1
          IDIV=IDIV+1
        ENDIF
      ENDDO
    ELSEIF(QFPTYPE%ILED(IJ)==3) THEN
!     Pair (Vor,Div) => select Div
      DO JLEV=1,QFPTYPE%ILEV(IJ)
        INC=QFPTYPE%ISPD(JLEV,IJ)
        IF (MYSETV == QFPTYPE%ISET(JLEV,IJ)) THEN
          DO JF=1,INC
            SPBFP(ISPB:ISPB,:)=ZSPDIV(IDIV:IDIV,:)
            ISPB=ISPB+1
          ENDDO
          IDIV=IDIV+1
          IVOR=IVOR+1
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TRANSDIR_FP
