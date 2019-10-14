SUBROUTINE ESETUP_PLL_RECF(YDGEOMETRY,MPI,KFLEVG)
  !     ------------------------------------------------------------------
  !**** *ESETUP_PLL_RECF*
  !
  !     Purpose. Prepare parallel domain decomposition
  !              for RF gridpoint localization in LAM using MPI
  !              Setup buffer sizes
  !     --------
  !     Interface. CALL ESETUP_PLL_RECF(...)
  !     ----------
  !     Author :
  !     --------
  !     Y. Michel, Nov 2016
  !
  !     Modifications :
  !     ---------------
  !     Jan 2017 : allocate only if necessary
  !     ------------------------------------------------------------------
  USE YOMMP0   , ONLY : NPROC, MYPROC, NPRTRV
  USE YOMLUN   , ONLY : NULOUT
  USE YOMHOOK  ,ONLY : LHOOK,   DR_HOOK
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOM_PLL_RECF, ONLY : TYPE_DOMAIN_DECOMPOSITION
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  
  IMPLICIT NONE
  !* Arguments
  TYPE(GEOMETRY), INTENT(IN)       :: YDGEOMETRY
  TYPE(TYPE_DOMAIN_DECOMPOSITION), INTENT(INOUT)   :: MPI
  INTEGER(KIND=JPIM), INTENT(IN)   :: KFLEVG
  !* Local variables
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

  INTEGER(KIND=JPIM)                :: IDLON_FS,ILPROC,JPROC
  !* ------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('ESETUP_PLL_RECF',0,ZHOOK_HANDLE)
  !* ------------------------------------------------------------
  !* Test over decomposition type
  !* ------------------------------------------------------------
  IF (NPRTRV>1) CALL ABOR1('B-LEVEL DECOMPOSITION NOT CODED YET')
  !* ------------------------------------------------------------
  WRITE(NULOUT,*) "===> ESETUP_PLL_RECF"
  IF (.NOT. ALLOCATED(MPI%NDLAT_FS)) ALLOCATE(MPI%NDLAT_FS(NPROC))
  IF (.NOT. ALLOCATED(MPI%NLENGLAT)) ALLOCATE(MPI%NLENGLAT(NPROC))
  !* Guess from local NGPTOT (i.e. YDGEOMETRY%YRGEM%NGPTOTL)
  DO JPROC=1,NPROC
     MPI%NDLAT_FS(JPROC)=YDGEOMETRY%YRGEM%NGPTOTL(JPROC,1)/YDGEOMETRY%YRDIM%NDLON
     MPI%NLENGLAT(JPROC)=MPI%NDLAT_FS(JPROC)*YDGEOMETRY%YRDIM%NDLSUR
  ENDDO
  WRITE(NULOUT,*) 'NDLAT_FS=',MPI%NDLAT_FS
  WRITE(NULOUT,*) 'NLENGLAT=',MPI%NLENGLAT
  !* ------------------------------------------------------------
  !* Setup longitudinal decomposition
  !* ------------------------------------------------------------
  IF (.NOT. ALLOCATED(MPI%NDLON_FS)) ALLOCATE(MPI%NDLON_FS(NPROC))
  IF (.NOT. ALLOCATED(MPI%NLENGLON)) ALLOCATE(MPI%NLENGLON(NPROC))
  !* This is maximum number of longitudes in a band
  IDLON_FS=1+YDGEOMETRY%YRDIM%NDLSUR/NPROC
  !* Solve for grid distribution (NPROC-L)*ILON_FS+L*(ILON_FS-1)=NDLSUR
  ILPROC=NPROC*IDLON_FS-YDGEOMETRY%YRDIM%NDLSUR
  IF (ILPROC<=0 .OR. ILPROC>=NPROC) THEN
     CALL ABOR1('ESETUP_PLL_RECF :: SETUP LONGITUDINAL DOMAIN DECOMPOSITION')
  ENDIF
  MPI%NDLON_FS(:)=IDLON_FS
  MPI%NDLON_FS((NPROC-ILPROC+1):NPROC)=IDLON_FS-1
  DO JPROC=1,NPROC
     MPI%NLENGLON(JPROC)=MPI%NDLON_FS(JPROC)*YDGEOMETRY%YRDIM%NDGLG
  ENDDO
  WRITE(NULOUT,*) 'NDLON_FS=',MPI%NDLON_FS
  WRITE(NULOUT,*) 'NLENGLON=',MPI%NLENGLON
  !* ------------------------------------------------------------
  !* Prepare sent counts (size of sent rectangles)
  !* ------------------------------------------------------------
  IF (.NOT. ALLOCATED(MPI%JSENDCOUNTS)) ALLOCATE(MPI%JSENDCOUNTS(NPROC))
  IF (.NOT. ALLOCATED(MPI%JSENDDISPL)) ALLOCATE(MPI%JSENDDISPL(NPROC))
  DO JPROC=1,NPROC
     !* KFLEVG vertical levels
     MPI%JSENDCOUNTS(JPROC)=KFLEVG*MPI%NDLAT_FS(MYPROC)*MPI%NDLON_FS(JPROC)
  ENDDO
  !* ------------------------------------------------------------
  !* Prepare sent displ, this is just the cumulated sum
  !* as we will take care of sending continous data (in EHORIZONTAL_LOC_GP)
  !* ------------------------------------------------------------
  MPI%JSENDDISPL(:)=0
  DO JPROC=2,NPROC
     MPI%JSENDDISPL(JPROC)=MPI%JSENDDISPL(JPROC-1)+MPI%JSENDCOUNTS(JPROC-1)
  ENDDO
  WRITE(NULOUT,*) 'JSENDCOUNTS=',MPI%JSENDCOUNTS
  !* ------------------------------------------------------------
  !* Prepare recv counts (size of received rectangles)
  !* ------------------------------------------------------------
  IF (.NOT. ALLOCATED(MPI%JRECVCOUNTS)) ALLOCATE(MPI%JRECVCOUNTS(NPROC))
  IF (.NOT. ALLOCATED(MPI%JRECVDISPL)) ALLOCATE(MPI%JRECVDISPL(NPROC))
  DO JPROC=1,NPROC
     !* KFLEVG vertical levels
     MPI%JRECVCOUNTS(JPROC)=KFLEVG*MPI%NDLON_FS(MYPROC)*MPI%NDLAT_FS(JPROC)
  ENDDO
  !* ------------------------------------------------------------
  !* Prepare recv displ, this is just the cumulated sum
  !* as we will take care of sending continous data (in EHORIZONTAL_LOC_GP)
  !* ------------------------------------------------------------
  MPI%JRECVDISPL(:)=0
  DO JPROC=2,NPROC
     MPI%JRECVDISPL(JPROC)=MPI%JRECVDISPL(JPROC-1)+MPI%JRECVCOUNTS(JPROC-1)
  ENDDO
  WRITE(NULOUT,*) 'JRECVCOUNTS=',MPI%JRECVCOUNTS
  WRITE(NULOUT,*) "<=== ESETUP_PLL_RECF"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('ESETUP_PLL_RECF',1,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
END SUBROUTINE ESETUP_PLL_RECF

