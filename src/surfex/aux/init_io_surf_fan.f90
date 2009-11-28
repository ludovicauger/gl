MODULE MODI_INIT_IO_SURF_FA_n

INTERFACE 

!######################
SUBROUTINE INIT_IO_SURF_FA_n(HPROGRAM,HMASK,HACTION)
!######################
!
IMPLICIT NONE
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM   
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION
!
END SUBROUTINE INIT_IO_SURF_FA_n

   END INTERFACE

END MODULE MODI_INIT_IO_SURF_FA_n

!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!     ######################
      SUBROUTINE INIT_IO_SURF_FA_n(HPROGRAM,HMASK,HACTION)
!     ######################
!
!!****  *INIT_IO_SURF_FA* Keep in memory the output files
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
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      P. Le Moigne 04/2004: distinguish in and out file name
!!      P. Le Moigne 04/2006: special HACTION='GTMSK' to initialize
!!                            a mask different of 'FULL ' in order 
!!                            to read dimensions only.
!!      B. Decharme   2008  : Change to switch between offline and online run
!!                            In online run, the mask must be always global
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURF_ATM_n, ONLY:NDIM_FULL
!
USE MODD_IO_SURF_FA, ONLY:NUNIT_TXT, NUNIT_FA,CFILEIN_TXT,CFILEOUT_TXT, &
                          CFILEIN_FA,CFILEOUT_FA,CDNOMC,IVERBFA,        &
                          NMASK,NLUOUT,NFULL,CMASK, LOPEN
USE MODI_GET_LUOUT
USE MODI_READ_SURF
!
IMPLICIT NONE
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM   
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION    
!
INTEGER, DIMENSION(:),POINTER  :: IMASK
INTEGER                        :: ILU,IRET, IL
LOGICAL                        :: LINLINE
CHARACTER(LEN=6)               :: YMASK    
!
REAL,DIMENSION(:), ALLOCATABLE :: ZFULL  ! total cover for arome/arpege
!
INTEGER                        :: INB ! number of articles in the file
!
!------------------------------------------------------------------------------
!
IF(HPROGRAM/='FA    '.AND.HPROGRAM/='AROME ') &
   CALL ABOR1_SFX('INIT_IO_SURF_FA: HPROGRAM is not good : Offline=FA or Inline=AROME !!')  
!
CALL GET_LUOUT(HPROGRAM,NLUOUT)   
!
LOPEN=.FALSE.
!
ILU  =0
YMASK=HMASK
!
IF (HACTION=='GTMSK') THEN
   OPEN(UNIT=NUNIT_TXT,FILE=CFILEIN_TXT,FORM='FORMATTED')
   CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC)
   WRITE(NLUOUT,*)'HPROGRAM ',HPROGRAM,' IO_INIT HACTION==GTMSK',NUNIT_FA,CFILEIN_FA
   CMASK = YMASK
   LOPEN=.TRUE.
   RETURN
ENDIF
!
IF (HACTION == 'READ ') THEN
   OPEN(UNIT=NUNIT_TXT,FILE=CFILEIN_TXT ,FORM='FORMATTED')
   CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC)
   WRITE(NLUOUT,*)'HPROGRAM ',HPROGRAM,' IO_INIT HACTION==READ',NUNIT_FA,CFILEIN_FA
   CALL FACAGE(CDNOMC,.TRUE.)
   IF (YMASK == 'FULL  ') THEN
      CMASK = YMASK
      CALL READ_SURF(HPROGRAM,'DIM_FULL',ILU,IRET)
      NFULL=ILU
      IF (HPROGRAM=='AROME ') THEN
         NDIM_FULL=ILU
      ENDIF
   ENDIF
   LOPEN=.TRUE.
ENDIF
!
!------------------------------------------------------------------------------
CMASK = YMASK
!------------------------------------------------------------------------------
!
IF (HPROGRAM=='AROME ') THEN
   NFULL = NDIM_FULL
   ALLOCATE(IMASK(NFULL))
   ALLOCATE(ZFULL(NFULL))
   ZFULL=1.
   CALL GET_1D_MASK(NFULL,NFULL,ZFULL,IMASK)
   DEALLOCATE(ZFULL)
ELSE
   IL    = NFULL
   CALL GET_TYPE_DIM_n(YMASK,IL)
   ALLOCATE(IMASK(IL))
   CALL GET_SURF_MASK_n(YMASK,IL,IMASK,NFULL,NLUOUT)
ENDIF
!
!------------------------------------------------------------------------------
!
ALLOCATE(NMASK(SIZE(IMASK)))
NMASK(:)=IMASK(:)
DEALLOCATE(IMASK)
!
!------------------------------------------------------------------------------
!
END SUBROUTINE INIT_IO_SURF_FA_n
