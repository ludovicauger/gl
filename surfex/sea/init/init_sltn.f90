SUBROUTINE INIT_SLT_n(HPROGRAM & ! Program calling unit
     )
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

USE MODD_SLT_n
USE MODD_SLT_SURF
USE MODI_DEFAULT_SLT_n
USE MODD_ISBA_n, ONLY:          &
     NSIZE_NATURE_P             & ! Number of nature points in a patch
     ,NR_NATURE_P               & ! Mask from patch --> nature vectors
     ,NPATCH                    & ! Maximum number of patches
     ,XVEGTYPE_PATCH              ! fraction (in a nature point) of a vegtype for a patch
USE MODI_READ_SLT_CONF_n          !module to read sea salt configuration from namelist
USE MODD_DATA_COVER_PAR, ONLY: NVT_NO, NVT_ROCK
USE MODD_SURF_ATM_n, ONLY: NSIZE_NATURE   ! Number of nature points
USE MODE_MODELN_SURFEX_HANDLER

IMPLICIT NONE

!PASSED VARIABLES
CHARACTER(LEN=*)      :: HPROGRAM              !Passing unit

!LOCAL VARIABLES
INTEGER             :: JVEG                  ! Counter for vegetation classes
INTEGER             :: JVEG_IN               ! Vegetation index
INTEGER             :: JPATCH                ! Counter for patches
INTEGER             :: JMODE                 ! Counter for sea salt modes
INTEGER             :: JMODE_IDX             ! Index for sea salt modes
INTEGER             :: ILUOUT
INTEGER             :: IMI                   ! Current model

!get output listing unit
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_SLT_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)

!Allocate memory for the real values which will be used by the model
ALLOCATE(XEMISRADIUS_SLT(NSLTMDE))
ALLOCATE(XEMISSIG_SLT(NSLTMDE))

IMI =  GET_CURRENT_MODEL_INDEX_SURFEX()
IF (IMI == 1) THEN
!Get default values for sea salt module
  CALL DEFAULT_SLT_n()
!Read default values (again!!) from description file
  CALL READ_DEFAULT_SLT_n(HPROGRAM)
END IF
!Get new default values if they are in namelist
CALL READ_SLT_CONF_n(HPROGRAM)

!Get initial size distributions. This is cut and pasted
!from dead routine dstpsd.F90
!Check for different source parameterizations
IF(CEMISPARAM_SLT.eq."Vig01")THEN
   CRGUNITS   = 'NUMB'
   XEMISRADIUS_INI_SLT(:) =  (/ 0.2,  2.0, 12. /)         ! [um]  Number median radius She84 p. 75 Table 1
   XEMISSIG_INI_SLT(:) = (/ 1.9     ,  2.0     ,  3.00    /)  ! [frc] Geometric standard deviation She84 p. 75 Table 1
ELSE  ! use default of Schultz et al, 2004
  CRGUNITS   = 'MASS'
  XEMISRADIUS_INI_SLT(:)=0.5*(/0.28, 2.25, 15.32/)! [um] Mass median radius
  XEMISSIG_INI_SLT(:) =   (/1.59, 2.00, 2.00/) ! [frc] Geometric standard deviation
ENDIF


DO JMODE=1,NSLTMDE
   JMODE_IDX=JORDER_SLT(JMODE)
   XEMISSIG_SLT(JMODE)=XEMISSIG_INI_SLT(JMODE_IDX)
IF (CRGUNITS=="MASS") THEN
   XEMISRADIUS_SLT(JMODE) =  XEMISRADIUS_INI_SLT(JMODE_IDX)  *&
             EXP(-3.d0 * (LOG(XEMISSIG_INI_SLT(JMODE_IDX)))**2)
ELSE
   XEMISRADIUS_SLT(JMODE) =  XEMISRADIUS_INI_SLT(JMODE_IDX)    
ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('INIT_SLT_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_SLT_n
