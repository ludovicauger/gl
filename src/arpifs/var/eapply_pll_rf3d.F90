SUBROUTINE EAPPLY_PLL_RF3D(YDGEOMETRY,PGP,PALPHAH,PMATGH,INORDER,INPASSES)
  !     ------------------------------------------------------------------
  !**** *EAPPLY_PLL_RF3D*     -
  !
  !     PURPOSE: APPLY 2D RECURSIVE FILTERS AT EACH VERTICAL LEVEL
  !     --------
  !
  !**   INTERFACE.
  !     ----------
  !
  !        *CALL* *EAPPLY_PLL_RF3D(...)*
  !
  !        INPUT:
  !               PGP   : 3d fields, gridpoint space
  !     AUTHOR.
  !     -------
  !     Y. Michel, Dec 2016.
  !
  !     MODIFICATIONS.
  !     --------------
  !         Jan 2017 : revert back to 3D version for less communications.
  !         Feb 2017 : anisotropic X/Y version
  !     ------------------------------------------------------------------

  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOM_PLL_RECF, ONLY : MPI3D
  USE YOMMP0   , ONLY : NPROC, MYPROC, NPRTRV
  USE YOMCST   , ONLY : RPI
  USE MPL_MODULE
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !* Arguments
  TYPE(GEOMETRY),          INTENT(IN) :: YDGEOMETRY
  REAL(KIND=JPRB)          ,INTENT(INOUT) :: PGP(:,:)
  REAL(KIND=JPRB)          ,INTENT(IN) :: PALPHAH(:,:)
  REAL(KIND=JPRB)          ,INTENT(IN) :: PMATGH(:,:,:)
  INTEGER(KIND=JPIM)       ,INTENT(IN) :: INORDER
  INTEGER(KIND=JPIM)       ,INTENT(IN) :: INPASSES
  !     ------------------------------------------------------------------
  !* Local variables
  INTEGER(KIND=JPIM)                 :: JGL,JND1,JND2,JPROC,JGF,JND3,JND4,JND
  INTEGER(KIND=JPIM)                 :: IPROC, JPASSES,ILEV,NFLEVGP1
  !* arrays to perform filtering and communications
  REAL(KIND=JPRB), ALLOCATABLE :: ZLON(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZLAT(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT(:,:),ZGTLON(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT_BUF(:), ZGTLON_BUF(:)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !* ------------------------------------------------------------
#include "apply_rf1d.intfb.h"
  !* ------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EAPPLY_PLL_RF3D',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
  ASSOCIATE(NDLON=>YDDIM%NDLON,NDGLG=>YDDIM%NDGLG,NDLSUR=>YDDIM%NDLSUR,&
       & NGPTOT=>YDGEM%NGPTOT)
    !* ------------------------------------------------------------
    !* Check arrays bounds
    !* ------------------------------------------------------------
  IF (SIZE(PGP,1)/=  NGPTOT) CALL ABOR1("BAD SIZE OF ARRAY")
  NFLEVGP1=SIZE(PGP,2)
  IF (SIZE(PALPHAH,1) /= INORDER) CALL ABOR1("BAD SIZE OF ARRAY")
  IF (SIZE(PALPHAH,2) /= NFLEVGP1) CALL ABOR1("BAD SIZE OF ARRAY")
  IF (SIZE(PMATGH,1) /= INORDER) CALL ABOR1("BAD SIZE OF ARRAY")
  IF (SIZE(PMATGH,2) /= INORDER) CALL ABOR1("BAD SIZE OF ARRAY")
  IF (SIZE(PMATGH,3) /= NFLEVGP1) CALL ABOR1("BAD SIZE OF ARRAY")
  !* ------------------------------------------------------------
  !* Allocate arrays
  !* ------------------------------------------------------------
  ALLOCATE(ZLON(NFLEVGP1,NDGLG))
  ALLOCATE(ZLAT(NFLEVGP1,NDLSUR))
  ALLOCATE(ZGTLAT(NFLEVGP1,MPI3D%NLENGLAT(MYPROC)))
  ALLOCATE(ZGTLON(NFLEVGP1,MPI3D%NLENGLON(MYPROC)))
  ALLOCATE(ZGTLAT_BUF(NFLEVGP1*MPI3D%NLENGLAT(MYPROC)))
  ALLOCATE(ZGTLON_BUF(NFLEVGP1*MPI3D%NLENGLON(MYPROC)))
  ZGTLAT=0.0_JPRB
  ZGTLAT_BUF=0.0_JPRB
  ZGTLON=0.0_JPRB
  ZGTLON_BUF=0.0_JPRB
  !* ------------------------------------------------------------
  !* Transposition of data FROM PGP TO LAT
  !* ------------------------------------------------------------
  ZGTLAT=0.0_JPRB
  !* Loop on latitudes in a band
  DO JGL=1,MPI3D%NDLAT_FS(MYPROC)
     JND1=1+(JGL-1)*NDLSUR
     JND2=JND1+NDLON-1
     JND3=1+(JGL-1)*NDLON
     JND4=JND3+NDLON-1
     IF (JND4>NGPTOT) CALL ABOR1('EAPPLY_PLL_RF3D:: PB WITH DATA TRANSPOSITION')
     DO ILEV=1,NFLEVGP1
        ZGTLAT(ILEV,JND1:JND2)=PGP(JND3:JND4,ILEV)
     ENDDO
  ENDDO
  !* ------------------------------------------------------------
  !* Do the recursive filtering on longitudes
  !* ------------------------------------------------------------
  !* Loop on vertical levels
  DO ILEV=1,NFLEVGP1
     !* Loop on latitudes in a band
     DO JGL=1,MPI3D%NDLAT_FS(MYPROC)
        JND1=1+(JGL-1)*NDLSUR
        JND2=JND1+NDLSUR-1
        !* Loop on RF passes
        DO JPASSES=1,INPASSES
           CALL APPLY_RF1D(ZGTLAT(ILEV,JND1:JND2),ZLAT(ILEV,:),PALPHAH(:,ILEV),PMATGH(:,:,ILEV))
           ZGTLAT(ILEV,JND1:JND2)=ZLAT(ILEV,:)
        ENDDO
     ENDDO
  ENDDO
  !* ------------------------------------------------------------
  !* Fill buffer with reorganized/transposed data
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = longitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in a band
     DO JGL=1,MPI3D%NDLAT_FS(MYPROC)
        JND1=1+(JGL-1)*NDLSUR
        JND3=JND1
        DO IPROC=1,JPROC-1
           JND3=JND3+MPI3D%NDLON_FS(IPROC)
        ENDDO
        JND4=JND3+MPI3D%NDLON_FS(JPROC)-1
        !* Loop on longitudes within a band
        DO JGF=JND3,JND4
           !* Loop on vertical levels
           DO ILEV=1,NFLEVGP1
              ZGTLAT_BUF(JND)=ZGTLAT(ILEV,JGF)
              JND=JND+1
           ENDDO
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLAT_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Global transposition FROM LAT TO LON
  !* ------------------------------------------------------------
  CALL MPL_ALLTOALLV(PSENDBUF=ZGTLAT_BUF,KSENDCOUNTS=MPI3D%JSENDCOUNTS,&
       & PRECVBUF=ZGTLON_BUF,KRECVCOUNTS=MPI3D%JRECVCOUNTS,&
       & KSENDDISPL=MPI3D%JSENDDISPL,KRECVDISPL=MPI3D%JRECVDISPL,&
       & CDSTRING='EAPPLY_PLL_RF3D')
  !* ------------------------------------------------------------
  !* Fill reorganized/transposed data from buffer
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = latitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in *this* band
     DO JGL=1,MPI3D%NDLAT_FS(JPROC)
        DO JND1=1,MPI3D%NDLON_FS(MYPROC)
           JND2=(JND1-1)*YDDIM%NDGLG+JGL
           DO IPROC=1,JPROC-1
              JND2=JND2+MPI3D%NDLAT_FS(IPROC)
           ENDDO
           !* Loop on vertical levels
           DO ILEV=1,NFLEVGP1
              ZGTLON(ILEV,JND2)=ZGTLON_BUF(JND)
              JND=JND+1
           ENDDO
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLON_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Do the recursive filtering on latitudes
  !* ------------------------------------------------------------
  !* Loop on vertical levels
  DO ILEV=1,NFLEVGP1
     !* Loop on longitudes in a band
     DO JGL=1,MPI3D%NDLON_FS(MYPROC)
        JND1=1+(JGL-1)*YDDIM%NDGLG
        JND2=JND1+YDDIM%NDGLG-1
        DO JPASSES=1,INPASSES
           CALL APPLY_RF1D(ZGTLON(ILEV,JND1:JND2),ZLON(ILEV,:),PALPHAH(:,ILEV),PMATGH(:,:,ILEV))
           ZGTLON(ILEV,JND1:JND2)=ZLON(ILEV,:)
        ENDDO
     ENDDO
  ENDDO
  !* ------------------------------------------------------------
  !* Fill buffer from reorganized data
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = latitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in *this* band
     DO JGL=1,MPI3D%NDLAT_FS(JPROC)
        DO JND1=1,MPI3D%NDLON_FS(MYPROC)
           JND2=(JND1-1)*YDDIM%NDGLG+JGL
           DO IPROC=1,JPROC-1
              JND2=JND2+MPI3D%NDLAT_FS(IPROC)
           ENDDO
           !* Loop on vertical levels
           DO ILEV=1,NFLEVGP1
              ZGTLON_BUF(JND)=ZGTLON(ILEV,JND2)
              JND=JND+1
           ENDDO
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLON_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Global transposition FROM LON TO LAT
  !* ------------------------------------------------------------
  CALL MPL_ALLTOALLV(PSENDBUF=ZGTLON_BUF,KSENDCOUNTS=MPI3D%JRECVCOUNTS,&
       & PRECVBUF=ZGTLAT_BUF,KRECVCOUNTS=MPI3D%JSENDCOUNTS,&
       & KSENDDISPL=MPI3D%JRECVDISPL,KRECVDISPL=MPI3D%JSENDDISPL,&
       & CDSTRING='EAPPLY_PLL_RF3D')
  !* ------------------------------------------------------------
  !* Fill reorganized data from buffer
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = longitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in a band
     DO JGL=1,MPI3D%NDLAT_FS(MYPROC)
        JND1=1+(JGL-1)*NDLSUR
        JND3=JND1
        DO IPROC=1,JPROC-1
           JND3=JND3+MPI3D%NDLON_FS(IPROC)
        ENDDO
        JND4=JND3+MPI3D%NDLON_FS(JPROC)-1
        !* Loop on longitudes within a band
        DO JGF=JND3,JND4
           !* Loop on vertical levels
           DO ILEV=1,NFLEVGP1
              ZGTLAT(ILEV,JGF)=ZGTLAT_BUF(JND)
              JND=JND+1
           ENDDO
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLAT_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Transposition FROM LAT TO PGP
  !* ------------------------------------------------------------
  PGP=0.0_JPRB
  !* Loop on latitudes in a band
  DO JGL=1,MPI3D%NDLAT_FS(MYPROC)
     JND1=1+(JGL-1)*NDLSUR
     JND2=JND1+NDLON-1
     JND3=1+(JGL-1)*NDLON
     JND4=JND3+NDLON-1
     IF (JND4>NGPTOT) CALL ABOR1('EAPPLY_PLL_RF3D:: PB WITH DATA TRANSPOSITION')
     DO ILEV=1,NFLEVGP1
        PGP(JND3:JND4,ILEV)=ZGTLAT(ILEV,JND1:JND2)
     ENDDO
  ENDDO
  !* ------------------------------------------------------------
  !* Free
  !* ------------------------------------------------------------
  DEALLOCATE(ZGTLAT_BUF)
  DEALLOCATE(ZGTLAT)
  DEALLOCATE(ZGTLON_BUF)
  DEALLOCATE(ZGTLON)
  DEALLOCATE(ZLAT)
  DEALLOCATE(ZLON)
  !* ------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EAPPLY_PLL_RF3D',1,ZHOOK_HANDLE)
!* ------------------------------------------------------------
END SUBROUTINE EAPPLY_PLL_RF3D
