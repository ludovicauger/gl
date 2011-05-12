!     #####################
      MODULE MODI_PGD_FIELD
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################
INTERFACE
      SUBROUTINE PGD_FIELD(HPROGRAM,HFIELD,HAREA,HFILE,HFILETYPE,PUNIF,PFIELD)
      
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM  ! Type of program
CHARACTER(LEN=*),  INTENT(IN) :: HFIELD    ! field name for prints
CHARACTER(LEN=3),  INTENT(IN) :: HAREA     ! area where field is defined
!                                          ! 'ALL' : everywhere
!                                          ! 'NAT' : on nature
!                                          ! 'TWN' : on town
!                                          ! 'SEA' : on sea
!                                          ! 'WAT' : on inland waters
CHARACTER(LEN=28), INTENT(IN) :: HFILE     ! data file name
CHARACTER(LEN=6),  INTENT(IN) :: HFILETYPE ! data file type
REAL,              INTENT(IN) :: PUNIF     ! prescribed uniform value for field
REAL, DIMENSION(:),INTENT(OUT):: PFIELD    ! physiographic field
!
END SUBROUTINE PGD_FIELD
END INTERFACE
END MODULE MODI_PGD_FIELD
!
!
!     #############################################################
      SUBROUTINE PGD_FIELD(HPROGRAM,HFIELD,HAREA,HFILE,HFILETYPE,PUNIF,PFIELD)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################################
!
!!**** *PGD_FIELD* monitor for averaging and interpolations of ISBA physiographic fields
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
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    10/12/97
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_PGD_GRID,       ONLY : NL
USE MODD_PGDWORK,        ONLY : XSUMVAL, NSIZE
USE MODD_SURF_ATM_n,     ONLY : XNATURE, XSEA, XTOWN, XWATER
!
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_TREAT_FIELD
USE MODI_INTERPOL_FIELD
USE MODI_PACK_SAME_RANK
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM  ! Type of program
CHARACTER(LEN=*),  INTENT(IN) :: HFIELD    ! field name for prints
CHARACTER(LEN=3),  INTENT(IN) :: HAREA     ! area where field is defined
!                                          ! 'ALL' : everywhere
!                                          ! 'NAT' : on nature
!                                          ! 'TWN' : on town
!                                          ! 'SEA' : on sea
!                                          ! 'WAT' : on inland waters
CHARACTER(LEN=28), INTENT(IN) :: HFILE     ! data file name
CHARACTER(LEN=6),  INTENT(IN) :: HFILETYPE ! data file type
REAL,              INTENT(IN) :: PUNIF     ! prescribed uniform value for field
REAL, DIMENSION(:),INTENT(OUT):: PFIELD    ! physiographic field
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER                        :: ILU    ! expected physical size of full surface array
INTEGER                        :: ILUOUT ! output listing logical unit
INTEGER, DIMENSION(:), POINTER :: IMASK  ! mask for packing from complete field to nature field
INTEGER                        :: IDIM   !

!
CHARACTER(LEN=20)   :: YFIELD
CHARACTER(LEN=6)    :: YMASK
REAL, DIMENSION(NL) :: ZFIELD    ! physiographic field on full grid
!-------------------------------------------------------------------------------
!
!*    1.      Initializations
!             ---------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PGD_FIELD',0,ZHOOK_HANDLE)
ZFIELD(:) = XUNDEF
!-------------------------------------------------------------------------------
!
!*    2.      Output listing logical unit
!             ---------------------------
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!-------------------------------------------------------------------------------
!
!*    3.      Read from file
!             --------------
!
!
IF (LEN_TRIM(HFILE)/=0) THEN
!        
!-------------------------------------------------------------------------------
!
!*    4.      Averages the field
!             ------------------
!
  ALLOCATE(NSIZE     (NL))
  ALLOCATE(XSUMVAL   (NL))
!
  NSIZE    (:) = 0.
  XSUMVAL  (:) = 0.
!
  YFIELD = '                    '
  YFIELD = HFIELD(1:MIN(LEN(HFIELD),20))
!
  CALL TREAT_FIELD(HPROGRAM,'SURF  ',HFILETYPE,'A_MESH',HFILE,   &
                   YFIELD,ZFIELD,HAREA                           )
!
!-------------------------------------------------------------------------------
!
!*    4.      Mask for the interpolations
!             ---------------------------
!
  SELECT CASE (HAREA)
    CASE ('LAN')
      WHERE ((XTOWN(:)+XNATURE(:))==0. .AND. NSIZE(:)==0 ) NSIZE(:) = -1
    CASE ('TWN')
      WHERE (XTOWN  (:)==0. .AND. NSIZE(:)==0 ) NSIZE(:) = -1
    CASE ('NAT')
      WHERE (XNATURE(:)==0. .AND. NSIZE(:)==0 ) NSIZE(:) = -1
    CASE ('SEA')
      WHERE (XSEA   (:)==0. .AND. NSIZE(:)==0 ) NSIZE(:) = -1
    CASE ('WAT')
      WHERE (XWATER (:)==0. .AND. NSIZE(:)==0 ) NSIZE(:) = -1

  END SELECT
!
!-------------------------------------------------------------------------------
!
!*    5.      Interpolation if some points are not initialized (no data for these points)
!             ------------------------------------------------
!
  CALL INTERPOL_FIELD(ILUOUT,NSIZE,ZFIELD(:),HFIELD,PDEF=PUNIF)
!
  DEALLOCATE(NSIZE    )
  DEALLOCATE(XSUMVAL  )
!
!-------------------------------------------------------------------------------
!
ELSEIF (PUNIF/=XUNDEF) THEN
!
!*    3.1     Use of the presribed field
!             --------------------------
!
  ZFIELD(:) = PUNIF
!
ELSE
!
  WRITE(ILUOUT,*) ' '
  WRITE(ILUOUT,*) '***********************************************************'
  WRITE(ILUOUT,*) '* Error in PGD field preparation of field : ', HFIELD
  WRITE(ILUOUT,*) '* There is no prescribed value and no input file          *'
  WRITE(ILUOUT,*) '***********************************************************'
  WRITE(ILUOUT,*) ' '
  CALL ABOR1_SFX('PGD_FIELD: NO PRESCRIBED VALUE NOR INPUT FILE FOR '//HFIELD)
!
END IF
!-------------------------------------------------------------------------------
!
!*    6.      Mask for the field
!             ------------------
!
SELECT CASE (HAREA)
  CASE ('LAN')
          YMASK = 'LAND  '
  CASE ('TWN')
          YMASK = 'TOWN  '
  CASE ('NAT')
          YMASK = 'NATURE'
  CASE ('SEA')
          YMASK = 'SEA   '
  CASE ('WAT')
          YMASK = 'WATER '
  CASE DEFAULT
          PFIELD(:) = ZFIELD(:)
          IF (LHOOK) CALL DR_HOOK('PGD_FIELD',1,ZHOOK_HANDLE)
          RETURN
END SELECT

CALL GET_TYPE_DIM_n(YMASK,IDIM)
IF (IDIM/=SIZE(PFIELD)) THEN
   WRITE(ILUOUT,*)'Wrong dimension of MASK: ',IDIM,SIZE(PFIELD)
   CALL ABOR1_SFX('PGD_FIELD: WRONG DIMENSION OF MASK')
ENDIF

ALLOCATE(IMASK(IDIM))
ILU=0
CALL GET_SURF_MASK_n(YMASK,IDIM,IMASK,ILU,ILUOUT)
CALL PACK_SAME_RANK(IMASK,ZFIELD(:),PFIELD(:))
DEALLOCATE(IMASK)

!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PGD_FIELD',1,ZHOOK_HANDLE)
END SUBROUTINE PGD_FIELD
