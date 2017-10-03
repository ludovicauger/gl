SUBROUTINE EAPPLY_PLL_RECF(YDGEOMETRY,PGP,PALPHAH)
  !     ------------------------------------------------------------------
  !**** *EAPPLY_PLL_RECF*     -
  !
  !     PURPOSE: APPLY 2D RECURSIVE FILTERS, FROM OOPS/ELOCALIZATION.
  !     --------
  !
  !**   INTERFACE.
  !     ----------
  !
  !        *CALL* *EAPPLY_PLL_RECF(...)*
  !
  !        INPUT:
  !               PGP2D   : 2d fields, gridpoint space
  !     AUTHOR.
  !     -------
  !     Y. Michel, Dec 2016.
  !
  !     MODIFICATIONS.
  !     --------------
  !     ------------------------------------------------------------------
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOM_PLL_RECF, ONLY : MPI2D,INORDER,INPASSES
  USE YOMMP0   , ONLY : NPROC, MYPROC, NPRTRV
  USE YOMCST   , ONLY : RPI
  USE MPL_MODULE
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !     ------------------------------------------------------------------
  !* Arguments
  TYPE(GEOMETRY),  INTENT(IN)       :: YDGEOMETRY
  REAL(KIND=JPRB), INTENT(INOUT) :: PGP(YDGEOMETRY%YRGEM%NGPTOT)
  REAL(KIND=JPRB), INTENT(IN) :: PALPHAH(INORDER)
  !     ------------------------------------------------------------------
  !* Local variables
  INTEGER(KIND=JPIM)                 :: JGL,JND1,JND2,JPROC,JGF,JND3,JND4,JND
  INTEGER(KIND=JPIM)                 :: IPROC, JPASSES

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !* arrays to perform filtering and communications
  REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT(:),ZGTLON(:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZGTLAT_BUF(:), ZGTLON_BUF(:)
  !* ------------------------------------------------------------
#include "apply_recf1d.intfb.h"
  !* ------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EAPPLY_PLL_RECF',0,ZHOOK_HANDLE)
  !* ------------------------------------------------------------
  !* Allocate arrays
  !* ------------------------------------------------------------
  ALLOCATE(ZGTLAT(MPI2D%NLENGLAT(MYPROC)))
  ALLOCATE(ZGTLON(MPI2D%NLENGLON(MYPROC)))
  ALLOCATE(ZGTLAT_BUF(MPI2D%NLENGLAT(MYPROC)))
  ALLOCATE(ZGTLON_BUF(MPI2D%NLENGLON(MYPROC)))
  ZGTLAT=0.0_JPRB
  ZGTLAT_BUF=0.0_JPRB
  ZGTLON=0.0_JPRB
  ZGTLON_BUF=0.0_JPRB
  !* ------------------------------------------------------------
  !* Transposition of data FROM PGP TO LAT
  !* ------------------------------------------------------------
  ZGTLAT=0.0_JPRB
  !* Loop on latitudes in a band
  DO JGL=1,MPI2D%NDLAT_FS(MYPROC)
     JND1=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLSUR
     JND2=JND1+YDGEOMETRY%YRDIM%NDLON-1
     JND3=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLON
     JND4=JND3+YDGEOMETRY%YRDIM%NDLON-1
     IF (JND4>YDGEOMETRY%YRGEM%NGPTOT) CALL ABOR1('EAPPLY_PLL_RECF:: PB WITH DATA TRANSPOSITION')
     ZGTLAT(JND1:JND2)=PGP(JND3:JND4)
  ENDDO
  !* ------------------------------------------------------------
  !* Do the recursive filtering on longitudes
  !* ------------------------------------------------------------
  !* Loop on latitudes in a band
  DO JGL=1,MPI2D%NDLAT_FS(MYPROC)
     JND1=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLSUR
     JND2=JND1+YDGEOMETRY%YRDIM%NDLSUR-1
     !* Loop on RF passes
     DO JPASSES=1,INPASSES
        CALL APPLY_RECF1D(PALPHAH,ZGTLAT(JND1:JND2),YDGEOMETRY%YRDIM%NDLSUR,INORDER)
     ENDDO
  ENDDO
  !* ------------------------------------------------------------
  !* Fill buffer with reorganized/transposed data
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = longitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in a band
     DO JGL=1,MPI2D%NDLAT_FS(MYPROC)
        JND1=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLSUR
        JND3=JND1
        DO IPROC=1,JPROC-1
           JND3=JND3+MPI2D%NDLON_FS(IPROC)
        ENDDO
        JND4=JND3+MPI2D%NDLON_FS(JPROC)-1
        !* Loop on longitudes within a band
        DO JGF=JND3,JND4
           ZGTLAT_BUF(JND)=ZGTLAT(JGF)
           JND=JND+1
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLAT_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Global transposition FROM LAT TO LON
  !* ------------------------------------------------------------
  CALL MPL_ALLTOALLV(PSENDBUF=ZGTLAT_BUF,KSENDCOUNTS=MPI2D%JSENDCOUNTS,&
       & PRECVBUF=ZGTLON_BUF,KRECVCOUNTS=MPI2D%JRECVCOUNTS,&
       & KSENDDISPL=MPI2D%JSENDDISPL,KRECVDISPL=MPI2D%JRECVDISPL,&
       & KCOMM=MPL_ALL_MS_COMM,CDSTRING='EAPPLY_PLL_RECF')
  !* ------------------------------------------------------------
  !* Fill reorganized/transposed data from buffer
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = latitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in *this* band
     DO JGL=1,MPI2D%NDLAT_FS(JPROC)
        DO JND1=1,MPI2D%NDLON_FS(MYPROC)
           JND2=(JND1-1)*YDGEOMETRY%YRDIM%NDGLG+JGL
           DO IPROC=1,JPROC-1
              JND2=JND2+MPI2D%NDLAT_FS(IPROC)
           ENDDO
           ZGTLON(JND2)=ZGTLON_BUF(JND)
           JND=JND+1
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLON_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Do the recursive filtering on latitudes
  !* ------------------------------------------------------------
  !* Loop on longitudes in a band
  DO JGL=1,MPI2D%NDLON_FS(MYPROC)
     JND1=1+(JGL-1)*YDGEOMETRY%YRDIM%NDGLG
     JND2=JND1+YDGEOMETRY%YRDIM%NDGLG-1
     DO JPASSES=1,INPASSES
        CALL APPLY_RECF1D(PALPHAH,ZGTLON(JND1:JND2),YDGEOMETRY%YRDIM%NDGLG,INORDER)
     ENDDO
  ENDDO
  !* ------------------------------------------------------------
  !* Fill buffer from reorganized data
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = latitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in *this* band
     DO JGL=1,MPI2D%NDLAT_FS(JPROC)
        DO JND1=1,MPI2D%NDLON_FS(MYPROC)
           JND2=(JND1-1)*YDGEOMETRY%YRDIM%NDGLG+JGL
           DO IPROC=1,JPROC-1
              JND2=JND2+MPI2D%NDLAT_FS(IPROC)
           ENDDO
           ZGTLON_BUF(JND)=ZGTLON(JND2)
           JND=JND+1
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLON_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Global transposition FROM LON TO LAT
  !* ------------------------------------------------------------
  CALL MPL_ALLTOALLV(PSENDBUF=ZGTLON_BUF,KSENDCOUNTS=MPI2D%JRECVCOUNTS,&
       & PRECVBUF=ZGTLAT_BUF,KRECVCOUNTS=MPI2D%JSENDCOUNTS,&
       & KSENDDISPL=MPI2D%JRECVDISPL,KRECVDISPL=MPI2D%JSENDDISPL,&
       & KCOMM=MPL_ALL_MS_COMM,CDSTRING='EAPPLY_PLL_RECF')
  !* ------------------------------------------------------------
  !* Fill reorganized data from buffer
  !* ------------------------------------------------------------
  JND=1
  !* Loop on NPROC = longitude decomposition
  DO JPROC=1,NPROC
     !* Loop on latitudes in a band
     DO JGL=1,MPI2D%NDLAT_FS(MYPROC)
        JND1=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLSUR
        JND3=JND1
        DO IPROC=1,JPROC-1
           JND3=JND3+MPI2D%NDLON_FS(IPROC)
        ENDDO
        JND4=JND3+MPI2D%NDLON_FS(JPROC)-1
        !* Loop on longitudes within a band
        DO JGF=JND3,JND4
           ZGTLAT(JGF)=ZGTLAT_BUF(JND)
           JND=JND+1
        ENDDO
     ENDDO
  ENDDO
  IF (JND-1/=SIZE(ZGTLAT_BUF)) CALL ABOR1('PROBLEM WITH BUFFER SIZE')
  !* ------------------------------------------------------------
  !* Transposition FROM LAT TO PGP
  !* ------------------------------------------------------------
  PGP=0.0_JPRB
  !* Loop on latitudes in a band
  DO JGL=1,MPI2D%NDLAT_FS(MYPROC)
     JND1=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLSUR
     JND2=JND1+YDGEOMETRY%YRDIM%NDLON-1
     JND3=1+(JGL-1)*YDGEOMETRY%YRDIM%NDLON
     JND4=JND3+YDGEOMETRY%YRDIM%NDLON-1
     IF (JND4>YDGEOMETRY%YRGEM%NGPTOT) CALL ABOR1('EAPPLY_PLL_RECF:: PB WITH DATA TRANSPOSITION')
     PGP(JND3:JND4)=ZGTLAT(JND1:JND2)
  ENDDO
  !* ------------------------------------------------------------
  !* Free
  !* ------------------------------------------------------------
  DEALLOCATE(ZGTLAT_BUF)
  DEALLOCATE(ZGTLAT)
  DEALLOCATE(ZGTLON_BUF)
  DEALLOCATE(ZGTLON)
  !* ------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EAPPLY_PLL_RECF',1,ZHOOK_HANDLE)
  !* ------------------------------------------------------------
END SUBROUTINE EAPPLY_PLL_RECF
