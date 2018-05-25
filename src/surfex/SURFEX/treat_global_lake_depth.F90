!     #########
      SUBROUTINE TREAT_GLOBAL_LAKE_DEPTH (DTCO, UG, U, USS, &
                                          HPROGRAM,PDEPTH,KSTATUS)
!     ##############################################################
!
!!**** *TREAT_GLOBAL_LAKE_DEPTH* monitor for averaging and interpolations of ISBA physiographic fields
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
!!    S. Faroux        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    17/02/11
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF, NUNDEF
USE MODD_PGD_GRID,       ONLY : NL
USE MODD_PGDWORK,        ONLY : XTNG, NSIZE, XFRAC_LDB
USE MODD_FLAKE_n,        ONLY : LKEEP_BAYS_A
USE MODD_SURF_ATM_n,     ONLY : CWATER, XWATER, XSEA
USE MODD_DATA_LAKE,      ONLY : CLAKELDB, CSTATUSLDB, NGRADDEPTH_LDB, NGRADSTATUS_LDB 
!
USE MODI_GET_LUOUT
USE MODI_TREAT_FIELD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
USE MODI_ABOR1_SFX

USE MODI_INTERPOL_FIELD


!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!
TYPE(DATA_COVER_t), INTENT(INOUT) :: DTCO
TYPE(SURF_ATM_GRID_t), INTENT(INOUT) :: UG
TYPE(SURF_ATM_t), INTENT(INOUT) :: U
TYPE(SURF_ATM_SSO_t), INTENT(INOUT) :: USS
!
 CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM  ! Type of program
REAL, DIMENSION(:),INTENT(OUT):: PDEPTH    ! physiographic field
INTEGER, DIMENSION(:),INTENT(OUT):: KSTATUS   ! physiographic field
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER                        :: ILUOUT ! output listing logical unit
INTEGER                        :: IDIM   !
INTEGER                        :: JI
!
INTEGER, DIMENSION(NL) :: ISTATUS
REAL, DIMENSION(NL) :: ZDEPTH, ZSTATUS    ! physiographic field on full grid
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!*    1.      Initializations
!             ---------------
!
IF (LHOOK) CALL DR_HOOK('TREAT_GLOBAL_LAKE_DEPTH',0,ZHOOK_HANDLE)
ZDEPTH(:) = XUNDEF
ZSTATUS(:) = XUNDEF
!-------------------------------------------------------------------------------
!
!*    2.      Output listing logical unit
!             ---------------------------
!
 CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!-------------------------------------------------------------------------------
!
!*    4.      Averages the field
!             ------------------
!
ALLOCATE(NSIZE     (NL))
ALLOCATE(XTNG      (NL,NGRADDEPTH_LDB))
ALLOCATE(XFRAC_LDB (NL))
XFRAC_LDB(:) = XUNDEF
!
NSIZE  (:) = 0.
XTNG   (:,:) = 0.
!
 CALL TREAT_FIELD(UG, U, USS, &
                  HPROGRAM,'SURF  ','DIRECT','A_LDBD', CLAKELDB,   &
                 'water depth         ',ZDEPTH,'WAT'              ) 
 CALL INTERPOL_FIELD(HPROGRAM,ILUOUT,NSIZE,ZDEPTH(:),'water depth         ',KNPTS=1)             

!
DEALLOCATE(XTNG)
ALLOCATE(XTNG      (NL,NGRADSTATUS_LDB))
!
NSIZE  (:) = 0.
XTNG   (:,:) = 0.
!
 CALL TREAT_FIELD(UG, U, USS, &
                  HPROGRAM,'SURF  ','DIRECT','A_LDBS', CSTATUSLDB,  &
                 'water status        ',ZSTATUS,'WAT'              )
!eInterpolation is possible, but only with the nearest neighbour method (KNPTS=1)
 CALL INTERPOL_FIELD(HPROGRAM,ILUOUT,NSIZE,ZSTATUS(:),'water status        ',KNPTS=1)
WHERE(ZSTATUS.NE.XUNDEF)
 ISTATUS = NINT(ZSTATUS)
ELSEWHERE
 ISTATUS=NUNDEF
END WHERE
 CALL INTERPOL_FIELD(HPROGRAM,ILUOUT,NSIZE,XFRAC_LDB(:),'ldb water fraction  ',KNPTS=1)
!ek_end

ISTATUS = NINT(ZSTATUS)
!
DEALLOCATE(NSIZE)
DEALLOCATE(XTNG)
!
!-------------------------------------------------------------------------------
!
!*    5.      Consistency check
!             ------------------
!
DO JI = 1, SIZE(ZDEPTH)

  IF(XWATER(JI).EQ.0.0.AND.XFRAC_LDB(JI).EQ.0.0) THEN 
    CYCLE   
  END IF

  IF(XWATER(JI).EQ.0.0.AND.XFRAC_LDB(JI).GT.0.0) THEN 
    ZDEPTH(JI) = 0.0
    ISTATUS(JI) = 0
    CYCLE
  END IF

  IF(XWATER(JI).GT.0.0.AND.XFRAC_LDB(JI).EQ.0.0) THEN 
    IF(XSEA(JI).GT.0.0) THEN
      IF(LKEEP_BAYS_A) THEN ! Return bays to the sea, if there is sea in the grid box
        XSEA(JI) = XSEA(JI)+XWATER(JI) 
        XWATER(JI) = 0.0
        ZDEPTH(JI) = XUNDEF
        ISTATUS(JI) = NUNDEF
      END IF
  ELSE
      ZDEPTH(JI) = 10.0
      ISTATUS(JI) = 1
  ENDIF
    CYCLE       
  END IF

  IF(XWATER(JI).GT.0.0.AND.XFRAC_LDB(JI).GT.0.0) THEN 
    IF(XWATER(JI)-XFRAC_LDB(JI).GT.0.0001) THEN
      IF( XSEA(JI).GT.0.0) THEN
        IF(LKEEP_BAYS_A) THEN ! Return bays to the sea, if there is sea in the grid box
          XSEA(JI)=XSEA(JI)+(XWATER(JI)-XFRAC_LDB(JI)) 
          XWATER(JI)=XFRAC_LDB(JI)
        END IF     
      END IF
    END IF
    CYCLE
  END IF 

ENDDO

! additional limitation for the lake depth, if FLake is used 
IF (CWATER=='FLAKE ') THEN
  DO JI = 1, SIZE(ZDEPTH)
    IF(ISTATUS(JI).NE.0.AND.ISTATUS(JI).NE.NUNDEF) THEN
      ZDEPTH(JI)=MAX(ZDEPTH(JI),1.0)
      ZDEPTH(JI)=MIN(ZDEPTH(JI),50.0)
    END IF
  END DO
END IF


!*    6.      Mask for the field
!             ------------------
!
PDEPTH=ZDEPTH
KSTATUS=ISTATUS
DEALLOCATE(XFRAC_LDB)
IF (LHOOK) CALL DR_HOOK('TREAT_GLOBAL_LAKE_DEPTH',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE TREAT_GLOBAL_LAKE_DEPTH
