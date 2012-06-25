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
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(OUT) :: KFIELD   ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
!
!*      0.2   Declarations of local variables

LOGICAL, DIMENSION(255) :: GCOVER
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZCOVER
INTEGER :: JCOVER
CHARACTER(LEN=16) :: YRECFM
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
      ALLOCATE(ZCOVER(NIU,NJU,255))
      ZCOVER(:,:,:) = 0.
      DO JCOVER=1,255
        IF (.NOT. GCOVER(JCOVER)) CYCLE
        WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
        CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ZCOVER(:,:,JCOVER),IGRID,ILENCH,YCOMMENT,KRESP)
      END DO
      SELECT CASE (HREC)
         CASE('DIM_SEA')
           KFIELD=COUNT(ZCOVER(NIB:NIE,NJB:NJE,1)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,242) &
                       +ZCOVER(NIB:NIE,NJB:NJE,243)>0.)
         CASE('DIM_TOWN')
           KFIELD=COUNT(ZCOVER(NIB:NIE,NJB:NJE,7)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,151) &
                       +ZCOVER(NIB:NIE,NJB:NJE,152) &
                       +ZCOVER(NIB:NIE,NJB:NJE,153) &
                       +ZCOVER(NIB:NIE,NJB:NJE,154) &
                       +ZCOVER(NIB:NIE,NJB:NJE,155) &
                       +ZCOVER(NIB:NIE,NJB:NJE,156) &
                       +ZCOVER(NIB:NIE,NJB:NJE,157) &
                       +ZCOVER(NIB:NIE,NJB:NJE,158) &
                       +ZCOVER(NIB:NIE,NJB:NJE,159) &
                       +ZCOVER(NIB:NIE,NJB:NJE,160) &
                       +ZCOVER(NIB:NIE,NJB:NJE,161)>0.)
         CASE('DIM_WATER')
           KFIELD=COUNT(ZCOVER(NIB:NIE,NJB:NJE,2)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,3)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,124) &
                       +ZCOVER(NIB:NIE,NJB:NJE,125) &
                       +ZCOVER(NIB:NIE,NJB:NJE,176) &
                       +ZCOVER(NIB:NIE,NJB:NJE,238) &
                       +ZCOVER(NIB:NIE,NJB:NJE,239) &
                       +ZCOVER(NIB:NIE,NJB:NJE,240) &
                       +ZCOVER(NIB:NIE,NJB:NJE,241)>0.)
         CASE('DIM_NATURE')
           KFIELD=COUNT(ZCOVER(NIB:NIE,NJB:NJE,1)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,2)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,3)   &
                       +ZCOVER(NIB:NIE,NJB:NJE,243)<1.-1.E-8)
      END SELECT
      DEALLOCATE(ZCOVER)
    END IF
  END IF

IF (LHOOK) CALL DR_HOOK('OLD_NDIM',1,ZHOOK_HANDLE)
END SUBROUTINE OLD_NDIM
