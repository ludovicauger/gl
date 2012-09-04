!     ###########################################################################
SUBROUTINE OI_SST_UPDATE(NDIM,PLAT,PLON,PSEA,PSST_IN,PSST,PALT,PALBF,PEMISF,PZ0F,PZ0H)
!     ###########################################################################
!
!!****  *OI_SST_UPDATE* - update SEA SURFACE TEMPERATURE field
!!
!!
!!    AUTHOR
!!    ------
!!     M. Homleid
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    16/12/2010
!!
!!****---------------------------------------------------------------------------
!
 USE MODI_OI_HOR_EXTRAPOL_SURF
 USE MODD_ASSIM
 USE MODD_CSTS,       ONLY :  XG
 USE MODD_SURF_PAR,   ONLY :  XUNDEF
 USE MODD_SURF_ATM_n, ONLY :  NDIM_SEA
!
 IMPLICIT NONE
!
!*     Declaration of arguments
!
 INTEGER,                  INTENT(IN)     :: NDIM     ! dimension of arrays
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLAT     ! latitude of each grid mesh.
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PLON     ! longitude of each grid mesh.
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PSEA     ! Fraction of sea
 REAL,   DIMENSION(NDIM),  INTENT(INOUT)  :: PSST_IN  ! New SST field, might have undefined values 
 REAL,   DIMENSION(NDIM),  INTENT(INOUT)  :: PSST     ! SST field to be updated 
 REAL,   DIMENSION(NDIM),  INTENT(IN)     :: PALT     ! Altitude
 REAL,   DIMENSION(NDIM),  INTENT(OUT)    :: PALBF    ! Background surface shortwavw albedo
 REAL,   DIMENSION(NDIM),  INTENT(OUT)    :: PEMISF   ! Background surface longwave emissivity
 REAL,   DIMENSION(NDIM),  INTENT(OUT)    :: PZ0F     ! 
 REAL,   DIMENSION(NDIM),  INTENT(OUT)    :: PZ0H     ! 
!
 INTEGER                                  :: I,J
 REAL,    DIMENSION(:), ALLOCATABLE       :: ZSSTINC
 LOGICAL, DIMENSION(:), ALLOCATABLE       :: OINTERP_SST
!
 IF ( NDIM_SEA .EQ. 0 ) RETURN
!
 ALLOCATE (OINTERP_SST(NDIM))
 ALLOCATE (ZSSTINC(NDIM))

 ZSSTINC(:) = 0.0
 WHERE ( PSST(:)/=XUNDEF )
   ZSSTINC(:) = PSST(:)
 END WHERE

 OINTERP_SST(:) = .FALSE.

!*     PSST updated at all sea points with PSST_IN where PSST_IN is available

 DO I=1,NDIM

   IF (PSST(I)/=XUNDEF) THEN
     IF (PSST_IN(I)/=XUNDEF) THEN
       PSST(I) = PSST_IN(I)
     ELSE
       OINTERP_SST(I) = .TRUE.
       PSST(I) = XUNDEF
     ENDIF
   ENDIF 

 ENDDO
!
!*     Extrapolation
!
 PSST_IN(:) = PSST(:)
 CALL OI_HOR_EXTRAPOL_SURF(NDIM,PLAT,PLON,PSST_IN,PLAT,PLON,PSST,OINTERP_SST,PALT)

 WHERE ( PSST(:)/=XUNDEF )
   ZSSTINC(:) = PSST(:) - ZSSTINC(:)
 END WHERE
 print *,'Mean SST increments over SEA   ',SUM(ZSSTINC,PSEA > 0.)/NDIM_SEA

!
!*     Print values produced by OI_HO_EXTRAPOL_SURF
!
 IF (LPRINT) THEN
   DO I=1,NDIM
    IF (OINTERP_SST(I)) THEN
      PRINT *,'Sea surface temperature set to ',PSST(I),'from nearest neighbour at I=',I
    ENDIF
   ENDDO
 ENDIF
!
 DEALLOCATE (OINTERP_SST)
 DEALLOCATE (ZSSTINC)
!
!*     Sea-ice surface properties set, but they are not written to any file...
!
 PALBF(:)    = XUNDEF
 PEMISF(:)   = XUNDEF
 PZ0F(:)     = XUNDEF
 PZ0H(:)     = XUNDEF

 DO I=1,NDIM
   IF ( PSST(I)/=XUNDEF ) THEN
! Over sea ice
      IF ( PSST(I) <= TMERGL ) THEN
        PALBF(I)   = SALBB
        PEMISF(I)  = SEMIB
        PZ0F(I)    = SZZ0B*XG
        PZ0H(I)    = RZHZ0G*SZZ0B*XG
      ELSE
! Over open sea
        PALBF(I)   = SALBM
        PEMISF(I)  = SEMIM
      ENDIF
    ENDIF
  ENDDO

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE OI_SST_UPDATE
