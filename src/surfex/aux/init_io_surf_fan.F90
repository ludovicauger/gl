MODULE MODI_INIT_IO_SURF_FA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

INTERFACE 

!######################
SUBROUTINE INIT_IO_SURF_FA_n(HMASK,HACTION)
!######################
!
IMPLICIT NONE
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION

END SUBROUTINE INIT_IO_SURF_FA_n

   END INTERFACE

END MODULE MODI_INIT_IO_SURF_FA_n

!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!---------------------------------------------------
!     ######################
      SUBROUTINE INIT_IO_SURF_FA_n(HMASK,HACTION)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_IO_SURF_FA,ONLY: NUNIT_TXT, NUNIT_FA,CFILEIN_TXT,CFILEOUT_TXT,  &
                          CFILEIN_FA,CFILEOUT_FA,CDNOMC,IVERBFA,         &
                          NMASK,NLUOUT,NFULL,NFULL_EXT, CMASK, LOPEN,    &
                          NDGL, NDLON, NDLUX, NDGUX, PERPK, PEBETA,      &
                          PELON0, PELAT0, PEDELX, PEDELY, PELON1, PELAT1
USE MODI_GET_LUOUT
USE MODI_READ_SURF
USE MODD_CSTS, ONLY : XPI
!
IMPLICIT NONE
!
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION    
!
INTEGER, DIMENSION(:),POINTER  :: IMASK
INTEGER                        :: ILU,IRET, IL
!
INTEGER                :: INB ! number of articles in the file
INTEGER                :: ITYPTR, ITRONC, INLATI, INXLON, INIVER
INTEGER, DIMENSION (1000) :: INLOPA, INOZPA
REAL, DIMENSION (1000)   :: ZSINLA
REAL, DIMENSION (200)   :: ZAHYBR, ZBHYBR
REAL                    :: ZSLAPO, ZCLOPO, ZSLOPO, ZCODIL, ZREFER
LOGICAL                 :: LOUTFAC
!
!------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_FA_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT('FA    ',NLUOUT)

LOPEN=.FALSE.
!
IF (HACTION=='GTMSK') THEN
   OPEN(UNIT=NUNIT_TXT,FILE=CFILEIN_TXT,FORM='FORMATTED')
   CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.TRUE.,IVERBFA,0,INB,CDNOMC)
   print*,'IO_INIT HACTION==GTMSK',NUNIT_FA,CFILEIN_FA
   CMASK = HMASK
   LOPEN=.TRUE.
   IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_FA_N',1,ZHOOK_HANDLE)
   RETURN
ENDIF
!
IF (HACTION == 'READ ') THEN
   OPEN(UNIT=NUNIT_TXT,FILE=CFILEIN_TXT ,FORM='FORMATTED')
   CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEIN_FA,'OLD',.TRUE.,.TRUE.,IVERBFA,0,INB,CDNOMC)
   CALL FACAGE(CDNOMC,.TRUE.)

   CMASK = HMASK
   IF (HMASK == 'FULL  ') THEN
      CALL READ_SURF('FA    ','DIM_FULL',ILU,IRET)
      NFULL = ILU
      NFULL_EXT = ILU
   ENDIF
   IF (HMASK == 'EXTZON') THEN
      CALL FACIES(CDNOMC, ITYPTR, ZSLAPO, ZCLOPO, ZSLOPO,       &
                          ZCODIL, ITRONC, INLATI, INXLON, INLOPA, &
                          INOZPA, ZSINLA, INIVER, ZREFER, ZAHYBR, &
                          ZBHYBR, LOUTFAC)
      NFULL_EXT = INLATI*INXLON
      NDGL   = INLATI
      NDLON  = INXLON
      NFULL  = INLOPA(4)*INLOPA(6)
      NDLUX  = INLOPA(4)
      NDGUX  = INLOPA(6)
      PEBETA = ZSLAPO
      PERPK  = ZSINLA(2)
      PELON0 = ZSINLA(3)*180./XPI
      PELAT0 = ZSINLA(4)*180./XPI
      PEDELX = ZSINLA(7)
      PEDELY = ZSINLA(8)
      PELON1 = ZSINLA(13)*180./XPI
      PELAT1 = ZSINLA(14)*180./XPI
   ENDIF 
   LOPEN=.TRUE.
ENDIF
!
!------------------------------------------------------------------------------
!
IL = NFULL
CALL GET_TYPE_DIM_n(HMASK,IL)
ALLOCATE(IMASK(IL))
CALL GET_SURF_MASK_n(HMASK,IL,IMASK,NFULL,NLUOUT)
!
ALLOCATE(NMASK(SIZE(IMASK)))
NMASK(:)=IMASK(:)
DEALLOCATE(IMASK)
!
!------------------------------------------------------------------------------
CMASK = HMASK
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_FA_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_IO_SURF_FA_n

