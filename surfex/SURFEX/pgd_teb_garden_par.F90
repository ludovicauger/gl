!     ########################
      MODULE MODI_PGD_TEB_GARDEN_PAR
!     ########################
INTERFACE
      SUBROUTINE PGD_TEB_GARDEN_PAR(HPROGRAM)
      
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
!
END SUBROUTINE PGD_TEB_GARDEN_PAR
END INTERFACE
END MODULE MODI_PGD_TEB_GARDEN_PAR
!
!
!     ##############################################################
      SUBROUTINE PGD_TEB_GARDEN_PAR(HPROGRAM)
!     ##############################################################
!
!!**** *PGD_TEB_GARDEN_PAR* monitor for averaging and interpolations of cover fractions
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    A. Lemonsu       Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    09/2009
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_COVER_PAR,    ONLY : NVEGTYPE
USE MODD_SURF_PAR,          ONLY : XUNDEF
USE MODD_TEB_GRID_n,        ONLY : NDIM
USE MODD_TEB_n,             ONLY : LECOCLIMAP
USE MODD_TEB_GARDEN_n,      ONLY : CISBA, CPHOTO, NPATCH, NGROUND_LAYER,                        &
                                    CTYPE_HVEG, CTYPE_LVEG, CTYPE_NVEG 
USE MODD_DATA_TEB_GARDEN_n, ONLY : XDATA_FRAC_HVEG, XDATA_FRAC_LVEG, XDATA_FRAC_NVEG,           &
                                    XDATA_LAI_HVEG , XDATA_LAI_LVEG ,                            &
                                    XDATA_H_HVEG 
!
USE MODD_PGDWORK,           ONLY : CATYPE
!
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_PGD_FIELD
!
USE MODE_POS_SURF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM     ! Type of program
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER               :: ILUOUT    ! output listing logical unit
INTEGER               :: ILUNAM    ! namelist file  logical unit
LOGICAL               :: GFOUND    ! true if namelist is found
!
INTEGER               :: JLAYER    ! loop counter on layers
INTEGER               :: JTIME     ! loop counter on time
INTEGER               :: JPATCH    ! loop counter on patch
INTEGER               :: JVEGTYPE  ! loop counter on vegtypes
!
REAL, DIMENSION(12)   :: XSTRESS   ! 1. if defensive /0. if offensive
!
!*    0.3    Declaration of namelists
!            ------------------------
!
INTEGER                                :: NTIME
INTEGER, PARAMETER                     :: NGROUND_MAX  = 20
INTEGER, PARAMETER                     :: NVEGTYPE_MAX = 12
INTEGER, PARAMETER                     :: NTIME_MAX    = 12
!
! type of vegetation
!
CHARACTER(LEN=4)                       :: CTYP_GARDEN_HVEG ! type of high vegetation
CHARACTER(LEN=4)                       :: CTYP_GARDEN_LVEG ! type of low  vegetation
CHARACTER(LEN=4)                       :: CTYP_GARDEN_NVEG ! type of bare soil
!
! uniform value
!
REAL                                   :: XUNIF_FRAC_HVEG  ! fractions of high vegetation
REAL                                   :: XUNIF_FRAC_LVEG  ! fractions of low  vegetation
REAL                                   :: XUNIF_FRAC_NVEG  ! fractions of bare soil
REAL,DIMENSION(NTIME_MAX)              :: XUNIF_LAI_HVEG   ! LAI       of high vegetation
REAL,DIMENSION(NTIME_MAX)              :: XUNIF_LAI_LVEG   ! LAI       of low  vegetation
REAL                                   :: XUNIF_H_HVEG     ! height of trees
!
! name of files containing data
!
CHARACTER(LEN=28)                      :: CFNAM_FRAC_HVEG  ! fractions of high vegetation
CHARACTER(LEN=28)                      :: CFNAM_FRAC_LVEG  ! fractions of low  vegetation
CHARACTER(LEN=28)                      :: CFNAM_FRAC_NVEG  ! fractions of bare soil
CHARACTER(LEN=28),DIMENSION(NTIME_MAX) :: CFNAM_LAI_HVEG   ! LAI       of high vegetation
CHARACTER(LEN=28),DIMENSION(NTIME_MAX) :: CFNAM_LAI_LVEG   ! LAI       of low  vegetation
CHARACTER(LEN=28)                      :: CFNAM_H_HVEG     ! height of trees
!
! type of files containing data
!
CHARACTER(LEN=28)                      :: CFTYP_FRAC_HVEG  ! fractions of high vegetation
CHARACTER(LEN=28)                      :: CFTYP_FRAC_LVEG  ! fractions of low  vegetation
CHARACTER(LEN=28)                      :: CFTYP_FRAC_NVEG  ! fractions of bare soil
CHARACTER(LEN=28),DIMENSION(NTIME_MAX) :: CFTYP_LAI_HVEG   ! LAI       of high vegetation
CHARACTER(LEN=28),DIMENSION(NTIME_MAX) :: CFTYP_LAI_LVEG   ! LAI       of low  vegetation
CHARACTER(LEN=28)                      :: CFTYP_H_HVEG     ! height of trees
!
REAL,DIMENSION(NDIM)                   :: ZDATA_Z0_HVEG,ZDATA_Z0_LVEG,ZDATA_Z0_NVEG
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
NAMELIST/NAM_DATA_TEB_GARDEN/ NTIME,                                             &
                               CTYP_GARDEN_HVEG, CTYP_GARDEN_LVEG,                &
                               CTYP_GARDEN_NVEG,                                  &
                               XUNIF_FRAC_HVEG, XUNIF_FRAC_LVEG, XUNIF_FRAC_NVEG, &
                               XUNIF_LAI_HVEG , XUNIF_LAI_LVEG ,                  &
                               XUNIF_H_HVEG   ,                                   &
                               CFNAM_FRAC_HVEG, CFNAM_FRAC_LVEG, CFNAM_FRAC_NVEG, &
                               CFNAM_LAI_HVEG , CFNAM_LAI_LVEG ,                  &
                               CFNAM_H_HVEG   ,                                   &
                               CFTYP_FRAC_HVEG, CFTYP_FRAC_LVEG, CFTYP_FRAC_NVEG, &
                               CFTYP_LAI_HVEG , CFTYP_LAI_LVEG ,                  &
                               CFTYP_H_HVEG 

!-------------------------------------------------------------------------------
!
!*    1.      Initializations
!             ---------------
!
IF (LHOOK) CALL DR_HOOK('MODI_PGD_TEB_GARDEN_PAR:PGD_TEB_GARDEN_PAR',0,ZHOOK_HANDLE)
CTYP_GARDEN_HVEG   = 'TREE'           ! Forest and trees
CTYP_GARDEN_LVEG   = 'PARK'           ! Grassland
CTYP_GARDEN_NVEG   = 'NO  '           ! No vegetation
!
XUNIF_FRAC_HVEG    = XUNDEF
XUNIF_FRAC_LVEG    = XUNDEF
XUNIF_FRAC_NVEG    = XUNDEF
XUNIF_LAI_HVEG     = XUNDEF
XUNIF_LAI_LVEG     = XUNDEF
XUNIF_H_HVEG       = XUNDEF
!
CFNAM_FRAC_HVEG    = '                            '
CFNAM_FRAC_LVEG    = '                            '
CFNAM_FRAC_NVEG    = '                            '
CFNAM_LAI_HVEG     = '                            '
CFNAM_LAI_LVEG     = '                            '
CFNAM_H_HVEG       = '                            '
!
CFTYP_FRAC_HVEG    = '      '
CFTYP_FRAC_LVEG    = '      '
CFTYP_FRAC_NVEG    = '      '
CFTYP_LAI_HVEG     = '      '
CFTYP_LAI_LVEG     = '      '
CFTYP_H_HVEG       = '      '
!
!-------------------------------------------------------------------------------
!
!*    2.      Input file for cover types
!             --------------------------
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL OPEN_NAMELIST(HPROGRAM,ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_DATA_TEB_GARDEN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_DATA_TEB_GARDEN)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
!
ALLOCATE(XDATA_FRAC_HVEG   (NDIM      ))
ALLOCATE(XDATA_FRAC_LVEG   (NDIM      ))
ALLOCATE(XDATA_FRAC_NVEG   (NDIM      ))
ALLOCATE(XDATA_LAI_HVEG    (NDIM,NTIME))
ALLOCATE(XDATA_LAI_LVEG    (NDIM,NTIME))
ALLOCATE(XDATA_H_HVEG      (NDIM      ))
!
CTYPE_HVEG = CTYP_GARDEN_HVEG
CTYPE_LVEG = CTYP_GARDEN_LVEG
CTYPE_NVEG = CTYP_GARDEN_NVEG
!
!-------------------------------------------------------------------------------
!
!*    3.      Uniform fields are prescribed
!             -----------------------------
!
CATYPE = 'ARI'
!
CALL PGD_FIELD(HPROGRAM,'FRAC_HVEG: fraction of high vegetation','TWN',CFNAM_FRAC_HVEG,   &
                CFTYP_FRAC_HVEG,XUNIF_FRAC_HVEG,XDATA_FRAC_HVEG(:)) 
!
CALL PGD_FIELD(HPROGRAM,'FRAC_LVEG: fraction of low vegetation' ,'TWN',CFNAM_FRAC_LVEG,   &
                CFTYP_FRAC_LVEG,XUNIF_FRAC_LVEG,XDATA_FRAC_LVEG(:)) 
!
CALL PGD_FIELD(HPROGRAM,'FRAC_NVEG: fraction of bare soil'      ,'TWN',CFNAM_FRAC_NVEG,   &
                CFTYP_FRAC_NVEG,XUNIF_FRAC_NVEG,XDATA_FRAC_NVEG(:)) 
!
!
DO JTIME=1,NTIME
!
 CALL PGD_FIELD(HPROGRAM,'LAI_HVEG: LAI of high vegetation','TWN',CFNAM_LAI_HVEG(JTIME),  &
                 CFTYP_LAI_HVEG(JTIME),XUNIF_LAI_HVEG(JTIME),XDATA_LAI_HVEG(:,JTIME)) 
!
 CALL PGD_FIELD(HPROGRAM,'LAI_LVEG: LAI of low  vegetation','TWN',CFNAM_LAI_LVEG(JTIME),  &
                 CFTYP_LAI_LVEG(JTIME),XUNIF_LAI_LVEG(JTIME),XDATA_LAI_LVEG(:,JTIME)) 
!
!
ENDDO
!
!
CALL PGD_FIELD(HPROGRAM,'H_HVEG: height of trees','TWN',CFNAM_H_HVEG,                     &
                CFTYP_H_HVEG,XUNIF_H_HVEG,XDATA_H_HVEG(:)) 
IF (LHOOK) CALL DR_HOOK('MODI_PGD_TEB_GARDEN_PAR:PGD_TEB_GARDEN_PAR',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE PGD_TEB_GARDEN_PAR
