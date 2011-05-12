!------------------------------------
MODULE MODI_INIT_IO_SURF_OL_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

INTERFACE 

!######################
SUBROUTINE INIT_IO_SURF_OL_n(HPROGRAM,HMASK,HSCHEME,HACTION)
!######################
!
IMPLICIT NONE
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM 
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=6),  INTENT(IN)  :: HSCHEME
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION

END SUBROUTINE INIT_IO_SURF_OL_n

   END INTERFACE

END MODULE MODI_INIT_IO_SURF_OL_n

!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!     ######################
      SUBROUTINE INIT_IO_SURF_OL_n(HPROGRAM,HMASK,HSCHEME,HACTION)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!!****  *INIT_IO_SURF_OL* Keep in memory the netcdf ID of the output files
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	F. Habets   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      modified 05/04 by P. LeMoigne *Meteo France*
!!=================================================================
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_IO_SURF_OL
!
USE MODI_READ_SURF
USE MODI_GET_LUOUT
!
IMPLICIT NONE
!
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM 
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=6),  INTENT(IN)  :: HSCHEME 
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION 


INTEGER, DIMENSION(:),POINTER :: IMASK
REAL,DIMENSION(:),ALLOCATABLE :: ZFULL
INTEGER::ILU,IRET, IL
INTEGER::ILUOUT
!------------------------------------------------------------------------------

      
 REAL(KIND=JPRB) :: ZHOOK_HANDLE
 IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_OL_N',0,ZHOOK_HANDLE)
 LMASK = .TRUE.

 CALL GET_LUOUT(HPROGRAM,ILUOUT)

 IF (HACTION=='READ') THEN
  CALL READ_SURF('OFFLIN','DIM_FULL',ILU,IRET)
 ELSE 
  CALL GET_DIM_FULL_n(ILU)
 ENDIF

 IL = ILU

 CALL GET_TYPE_DIM_n(HMASK,IL)
 ALLOCATE(IMASK(IL))
 CALL GET_SURF_MASK_n(HMASK,IL,IMASK,ILU,ILUOUT)

 ALLOCATE(NMASK(SIZE(IMASK)))
 NMASK(:)=IMASK(:)
 DEALLOCATE(IMASK)

 IF (HACTION=='READ')  THEN 
   IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_OL_N',1,ZHOOK_HANDLE)
   RETURN
 ENDIF

 IF (.NOT. LDEFINED_SURF_ATM) THEN
    CALL INIT_OUTFN_SURF_ATM_n
    LDEFINED_SURF_ATM=.TRUE.
 ENDIF
 
 IF (HMASK=='NATURE' .AND. .NOT. LDEFINED_NATURE) THEN
    IF (HSCHEME=='ISBA  ') CALL INIT_OUTFN_ISBA_n
    LDEFINED_NATURE=.TRUE.
 ENDIF

 IF (HMASK=='SEA   ' .AND. .NOT. LDEFINED_SEA) THEN
    IF (HSCHEME=='SEAFLX') CALL INIT_OUTFN_SEA_n
    LDEFINED_SEA=.TRUE.
 ENDIF

 IF (HMASK=='WATER ' .AND. .NOT. LDEFINED_WATER) THEN
    IF (HSCHEME=='WATFLX') CALL INIT_OUTFN_WATER_n
    IF (HSCHEME=='FLAKE ') CALL INIT_OUTFN_FLAKE_n
    LDEFINED_WATER=.TRUE.
 ENDIF

 IF (HMASK=='TOWN  ' .AND. .NOT. LDEFINED_TOWN) THEN
    IF (HSCHEME=='TEB   ') CALL INIT_OUTFN_TEB_n
    LDEFINED_TOWN=.TRUE.
 ENDIF
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_OL_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_IO_SURF_OL_n

