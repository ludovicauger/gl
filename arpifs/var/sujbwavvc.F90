SUBROUTINE SUJBWAVVC (KSCALE,KNUMB,PLON,PLAT,PVOR,PDIV,PT,PQ,PO3,PSP)

!      SUJBWAVVC - Calculate vertical correlations for wavelet Jb

!     NB: This routine does not give bit-identical results if you change
!     the number of processors. This is OK because it is only called when
!     calculating the Jb statistics.

!     Arguments :
!     -----------
!     Input:
!       KSCALE - Wavelet scale
!       KNUMB - number of elements for which computations are performed
!       PLON   - longitudes of gridpoints
!       PLAT   - latitudes of gridpoints
!       PVOR - zonal wind
!       PDIV - meridional wind
!       PT   - temperature
!       PQ   - specific humidity
!       PO3  - ozone
!       PSP  - surface pressure

!     Implicit Output: VCORVO, etc. vertical correlation structures

!     Author:  M. Fisher  *ECMWF* (based on JBVCORG)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL   1998-06-23.
!     M. Fisher :2000-08-24 - Distributed the matrices
!     M. Fisher :2001-10-09 - Reordered the calculation to avoid excessive
!                             message passing.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMWAVELET,ONLY : VCORVO, VCORTPS, VCORD, VCORQ, VCORO3
USE YOM_YGFL , ONLY : YQ,YO3

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
REAL(KIND=JPRB)                  :: PLON(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PLAT(NPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(NPROMA) 
REAL(KIND=JPRB) :: ZTPS0(NPROMA,NFLEVG+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!                   Vorticity

IF (LHOOK) CALL DR_HOOK('SUJBWAVVC',0,ZHOOK_HANDLE)
CALL UPDM (PVOR,NFLEVG,VCORVO(KSCALE))

!                 Divergence

CALL UPDM (PDIV,NFLEVG,VCORD(KSCALE))

!                 Unbalanced Mass

ZTPS0(1:KNUMB,1:NFLEVG) = PT(1:KNUMB,:)
ZTPS0(1:KNUMB,NFLEVG+1) = PSP(1:KNUMB)

CALL UPDM (ZTPS0,NFLEVG+1,VCORTPS(KSCALE))

!                 Specific humidity

IF (YQ%LSP) THEN
  CALL UPDM (PQ,NFLEVG,VCORQ(KSCALE))
ENDIF

!                 Ozone

IF (YO3%LSP) THEN
  CALL UPDM (PO3,NFLEVG,VCORO3(KSCALE))
ENDIF

!                 Passive Tracer

IF (LHOOK) CALL DR_HOOK('SUJBWAVVC',1,ZHOOK_HANDLE)

CONTAINS
SUBROUTINE UPDM (PGPBUF,KNLEVG,YD_PVC)

USE YOMCST   , ONLY : RPI
USE YOMWAVELET,ONLY : WAVELET_VCOR_STRUCT
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KNLEVG
REAL(KIND=JPRB), DIMENSION(NPROMA,KNLEVG), INTENT(IN) :: PGPBUF
TYPE (WAVELET_VCOR_STRUCT):: YD_PVC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILM, JGP, ILATN, JJ, JI, JLAT, JLON
REAL(KIND=JPRB)    :: ZLONGP, ZLATGP, ZCOLUMN(KNLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     Loop over gridpoints

IF (LHOOK) CALL DR_HOOK('UPDM',0,ZHOOK_HANDLE)
DO JGP=1,KNUMB
  ZLONGP=PLON(JGP)
  ZLATGP=PLAT(JGP)

!         Find which matrix is updated by the gridpoint

  ILATN = 1
  DO JLAT=1,YD_PVC%NLATS-1
    IF (ZLATGP > 0.5_JPRB*( YD_PVC%LATSG(JLAT+YD_PVC%NLAT_OFFSET  ) &
     & +YD_PVC%LATSG(JLAT+YD_PVC%NLAT_OFFSET+1))) EXIT  
    ILATN=ILATN+1
  ENDDO

  ILM=SUM(YD_PVC%NLONS(1:ILATN-1))+1
  DO JLON=1,YD_PVC%NLONS(ILATN)-1
    IF (ABS( YD_PVC%LON0G(ILATN+YD_PVC%NLAT_OFFSET) &
     & +REAL(JLON-1+YD_PVC%NLON_OFFSET(ILATN),JPRB)*YD_PVC%DLON(ILATN) &
     & -ZLONGP) <=0.5_JPRB*YD_PVC%DLON(ILATN)  .OR.  &
     & ABS( YD_PVC%LON0G(ILATN+YD_PVC%NLAT_OFFSET) &
     & +REAL(JLON-1+YD_PVC%NLON_OFFSET(ILATN),JPRB)*YD_PVC%DLON(ILATN) &
     & -ZLONGP) >=2.0_JPRB*RPI-0.5*YD_PVC%DLON(ILATN) ) EXIT  
    ILM=ILM+1
  ENDDO

!         Update the matrix using a running mean formula

  YD_PVC%NSAMPS(ILM) = YD_PVC%NSAMPS(ILM) + 1

  ZCOLUMN(:) = PGPBUF(JGP,:)

!OCL NOVREC
  DO JJ=1,KNLEVG
    DO JI=1,KNLEVG
      YD_PVC%MATS(JI,JJ,ILM) =                            &
       & (REAL(YD_PVC%NSAMPS(ILM)-1,JPRB)/REAL(YD_PVC%NSAMPS(ILM),JPRB))  &
       & *YD_PVC%MATS(JI,JJ,ILM)                        &
       & + (ZCOLUMN(JI)-YD_PVC%SAMPAV(JI,ILM))   &
       & *(ZCOLUMN(JJ)-YD_PVC%SAMPAV(JJ,ILM))   &
       & *( REAL(YD_PVC%NSAMPS(ILM)-1,JPRB) &
       & /(REAL(YD_PVC%NSAMPS(ILM),JPRB)*REAL(YD_PVC%NSAMPS(ILM),JPRB)))  
    ENDDO
  ENDDO

  YD_PVC%SAMPAV(:,ILM) = YD_PVC%SAMPAV(:,ILM)            &
   & + (ZCOLUMN(:)-YD_PVC%SAMPAV(:,ILM))/REAL(YD_PVC%NSAMPS(ILM),JPRB)  
ENDDO

IF (LHOOK) CALL DR_HOOK('UPDM',1,ZHOOK_HANDLE)
END SUBROUTINE UPDM

END SUBROUTINE SUJBWAVVC
