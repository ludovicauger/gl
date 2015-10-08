SUBROUTINE STORE_SEKF_CV(YDGEOMETRY,KIDIA,KFDIA,KLON,&
 & KSTGLO, KSTEP,&
 & PVSM_ML, PT2M_TEMP, PTD2M_TEMP,&
 & PTB_CMEM,&
 & KSTYPE)

!**** *STORE_SEKF_CV*  - store soil moisture and 2 m temperature fields from 
!                        the fg and perturbed SEKF model runs

!     Input parameters.
!     -----------------

!     KIDIA      :  Start of horizontal loop
!     KFDIA      :  End of horizontal loop
!     KLON       :  Horizontal dimension
!     KSTEP      :  Actual model time step
!     KSTGLO     :  Block number
!     PVSM_ML    :  Multi layer volumetric soil moisture at time t
!     PT2M_TEMP  :  Temperature at 2 m at time t
!     PTD2M_TEMP :  Dew point temperature at 2 m at time t
!     PTB_CMEM   :  Microwave radiances computed with CMEM at time t
!     KSTYPE     :  Soil type to be used in SEKF for error matrices structures

!     Purpose.
!     --------
!     (1) Store soil moisture and screen level parameter fields from the SEKF runs

!**   Interface.
!     ----------
!        *CALL* *STORE_SEKF_CV(...)

!        Explicit arguments :      None
!        --------------------

!        Implicit arguments :      None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Drusch  *ECMWF*

!     Modifications.
!     --------------
!        J. Munoz Sabater  Jan-2012 :  store perturbed TB in L-band
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE YOMSEKF  , ONLY : T2M_FG, TD2M_FG, VOL_SM_FG, TTB_FG, NSLAY, N_SEKF_PT, STYPE
USE YOMSMOS  , ONLY : NPOL_MAX, NANG_MAX

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB), INTENT(IN)     ::  PVSM_ML(YDGEOMETRY%YRDIM%NPROMA,NSLAY)
REAL(KIND=JPRB), INTENT(IN)     ::  PT2M_TEMP(YDGEOMETRY%YRDIM%NPROMA), PTD2M_TEMP(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB), INTENT(IN)     ::  PTB_CMEM(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
INTEGER(KIND=JPIM), INTENT(IN)  ::  KSTYPE(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM), INTENT(IN)  ::  KLON, KIDIA, KFDIA, KSTEP
INTEGER(KIND=JPIM), INTENT(IN)  ::  KSTGLO
REAL(KIND=JPRB)     ::  ZHOOK_HANDLE
INTEGER(KIND=JPIM)              ::  IBLK, JL, JK
INTEGER(KIND=JPIM)              ::  IPOL, IANG, IROF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STORE_SEKF_CV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT)

! store volumetric soil moisture
IBLK=(KSTGLO-1)/KLON + 1
DO JK=1,NSLAY
  DO JL=KIDIA,KFDIA
    VOL_SM_FG(JL,JK,IBLK,KSTEP,N_SEKF_PT+1) = PVSM_ML(JL,JK)
  ENDDO
ENDDO

! store screen level parameters
IBLK=(KSTGLO-1)/KLON + 1
TTB_FG(:,IBLK,:,:,KSTEP,N_SEKF_PT+1) = RMDI
DO JL=KIDIA,KFDIA
  T2M_FG(JL,IBLK,KSTEP,N_SEKF_PT+1) = PT2M_TEMP(JL)
  TD2M_FG(JL,IBLK,KSTEP,N_SEKF_PT+1) = PTD2M_TEMP(JL)
  STYPE(JL,IBLK) = KSTYPE(JL)

  IROF = JL+(IBLK-1)*KLON
   DO IPOL = 0, NPOL_MAX-1
     DO IANG = 1, NANG_MAX
       IF (PTB_CMEM(IROF,IPOL,IANG) /= RMDI) TTB_FG(JL,IBLK,IPOL,IANG,KSTEP,N_SEKF_PT+1) = PTB_CMEM(IROF,IPOL,IANG)
     ENDDO
   ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STORE_SEKF_CV',1,ZHOOK_HANDLE)
END SUBROUTINE STORE_SEKF_CV
