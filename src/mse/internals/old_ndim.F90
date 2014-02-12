SUBROUTINE OLD_NDIM(HREC,KFIELD,KRESP)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!!****  *OLD_NDIM* - routine to read old MESONH files
!!
!!    AUTHOR
!!    ------
!!
!!      V.Masson        *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     dec 2005
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO, ONLY : COUT, CFILE, NIU, NJU, NIB, NJB, NIE, NJE
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(OUT) :: KFIELD   ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
!
!*      0.2   Declarations of local variables

LOGICAL, DIMENSION(255) :: GCOVER
INTEGER, DIMENSION(255) :: ICOVER_IDX
REAL, DIMENSION(:,:), ALLOCATABLE :: ZCOVER, ZCOVER_SUM
INTEGER :: JCOVER, JCOVER_NIDX, JJ
CHARACTER(LEN=12)  :: YRECFM
CHARACTER(LEN=100) :: YCOMMENT
!!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string
INTEGER           :: ILEN 
INTEGER           :: IIMAX, IJMAX

!----------------------------------------------------------------------------

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('OLD_NDIM',0,ZHOOK_HANDLE)
  IF (HREC=='DIM_FULL') THEN
    CALL FMREAD(CFILE,'IMAX',COUT,ILEN,IIMAX,IGRID,ILENCH,YCOMMENT,KRESP)
    CALL FMREAD(CFILE,'JMAX',COUT,ILEN,IJMAX,IGRID,ILENCH,YCOMMENT,KRESP)
    KFIELD = IIMAX * IJMAX
  ELSE
    YRECFM='COVER'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,GCOVER(:),IGRID,ILENCH,YCOMMENT,KRESP)
    IF (KRESP/=0) THEN
      CALL FMREAD(CFILE,'IMAX',COUT,ILEN,IIMAX,IGRID,ILENCH,YCOMMENT,KRESP)
      CALL FMREAD(CFILE,'JMAX',COUT,ILEN,IJMAX,IGRID,ILENCH,YCOMMENT,KRESP)
      KFIELD = IIMAX * IJMAX
    ELSE
      KFIELD = 0

      JCOVER_NIDX = 0
      SELECT CASE (HREC)
         CASE('DIM_SEA')
           JCOVER_NIDX =  3
           ICOVER_IDX(1 : 3) = (/  1,242,243/)
         CASE('DIM_TOWN')
           JCOVER_NIDX = 12
           ICOVER_IDX(1 :12) = (/  7,151,152,153,154,155,156,157,158,159,160,161/)
         CASE('DIM_WATER')
           JCOVER_NIDX =  9
           ICOVER_IDX(1 : 9) = (/  2,  3,124,125,176,238,239,240,241/)
         CASE('DIM_NATURE')
           JCOVER_NIDX =  4
           ICOVER_IDX(1 : 4) = (/  1,  2,  3,243/)
      END SELECT

      IF (JCOVER_NIDX > 0) THEN
        ALLOCATE(ZCOVER(NIU,NJU))
        ALLOCATE(ZCOVER_SUM(NIB:NIE,NJB:NJE))
        ZCOVER_SUM(:,:) = 0.
        DO JJ=1,JCOVER_NIDX
          JCOVER = ICOVER_IDX(JJ)
          IF (.NOT. GCOVER(JCOVER)) CYCLE
          WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
          CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZCOVER(:,:),IGRID,ILENCH,YCOMMENT,KRESP)
          ZCOVER_SUM(NIB:NIE,NJB:NJE) = ZCOVER_SUM(NIB:NIE,NJB:NJE) + ZCOVER(NIB:NIE,NJB:NJE)
        END DO
        DEALLOCATE(ZCOVER)

        SELECT CASE (HREC)
           CASE('DIM_SEA')
             KFIELD=COUNT(ZCOVER_SUM(:,:)>0.)
           CASE('DIM_TOWN')
             KFIELD=COUNT(ZCOVER_SUM(:,:)>0.)
           CASE('DIM_WATER')
             KFIELD=COUNT(ZCOVER_SUM(:,:)>0.)
           CASE('DIM_NATURE')
             KFIELD=COUNT(ZCOVER_SUM(:,:)<1.-1.E-8)
        END SELECT
        DEALLOCATE(ZCOVER_SUM)
      END IF ! IF (JCOVER_NIDX > 0) THEN
    END IF
  END IF

IF (LHOOK) CALL DR_HOOK('OLD_NDIM',1,ZHOOK_HANDLE)
END SUBROUTINE OLD_NDIM
